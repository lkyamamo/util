# Shock voxels computed inside the LAMMPS run with `fix python/invoke`, up to 10⁹ atoms

**State:** approved (by the owner, 2026-12-04)

## Goal

Each frame's voxels are saved while LAMMPS runs, so the full trajectory is never written or kept. It works at 10⁹
atoms. The output is the same `output_<step>.h5` as today, so the merge, viewer and plots do not change.

Owner's decisions (2026-12-04):

- Use `fix python/invoke`, not a C++ fix.
- All LAMMPS work happens on CARC; there is no local LAMMPS build.
- The route that reads old trajectories moves into its own subdirectory.

## Scope

- `analysis/shock/voxel_sums.py` (new)
- `analysis/shock/voxel_frame.py` (new)
- `analysis/shock/insitu_voxels.py` (new)
- `analysis/shock/test_insitu_voxels.py` (new)
- `analysis/shock/from_trajectory/` (new; the moved files and its README)
- `analysis/shock/voxel_analysis.py` (moves)
- `analysis/shock/test_voxel_analysis.py` (moves)
- `analysis/shock/voxel_analysis.slurm` (moves)
- `analysis/shock/submit_voxel_pipeline.sh` (moves)
- `analysis/shock/submit_voxel_pipeline.conf.example` (moves)
- `analysis/shock/merge_h5.py`
- `analysis/shock/merge_h5.slurm`
- `analysis/shock/test_merge_h5.py`
- `analysis/shock/README.md`
- `analysis/shock/etc/` (paths in the design notes)
- `.gitignore` (the moved conf)

## Approach

Depends on the amendments of 2026-12-02 and 2026-12-04 of `plans/shock-voxel-rework.md` (force-virial pressure, jet
tip from the hydronium rod, no per-atom stress). That ships first, so both routes share one definition.

1. **Test the pieces together on CARC.** Two short jobs, 1 node then 4: a Python function called by the fix, in which
   every rank reports its atom count through `mpi4py`. If it fails, work stops and the owner decides how to go on.
   Checked read-only on 2026-12-04: `lmp_mpi_phonon_2019_20261202_mod` has the PYTHON package, exports
   `lammps_extract_*` and links Python 3.11.9; the `struc_analysis` venv has the same Python, and its `mpi4py` loads the
   same OpenMPI 5.0.5.
   **Passed on 2026-12-04** (jobs 7347590 and 7347591, 64 and 256 ranks, the 18,144-atom system of run 0313): every
   atom counted, and the pressure summed in Python from the per-atom virial equals the thermo value to all 10 printed
   digits. Files: `/scratch2/lkyamamo/voxel_python_test_20261204/` on CARC. <!-- allow-path -->
2. **Separate the old trajectory route from the shared code.** Existing output does not change.
   - To `analysis/shock/from_trajectory/`: the dump reader and frame index (`voxel_analysis.py`), its SLURM script,
     submit script, conf example and tests.
   - Shared, in `analysis/shock/`: `merge_h5.py`, the viewer, the plots, `voxel_sums.py` (the per-voxel sums, numpy
     only, so thousands of ranks load it quickly) and `voxel_frame.py` (everything from the sums to the finished h5).
3. **`insitu_voxels.py`**, called every N steps by `fix python/invoke ... end_of_step`:
   - Each rank reads its own atoms in place, wraps them into the box and sums only the voxels it touches.
   - Ranks send those voxels, and their atoms in the (padded) hydronium rod, to rank 0 one at a time. Only rank 0 holds
     the full grid. The rod atoms give the hydronium counts and the rod's water density, which the merge turns into the
     jet tip.
   - The h5 is written under a temporary name, then renamed.
   - A Python error is printed and aborts the run: the 2019 fix ignores Python errors, which would lose frames silently.
   - The fix does not fire on the first step, so the starting frame is one call after `run 0`.
   - Settings come from the conf's variable names, exported by the job script.
4. **Docs:** the input lines, job-script lines and limits in the READMEs.

Rejected: `fix ave/chunk` (every rank holds the whole grid, about 6 GB per rank at 10⁹ atoms) and a C++ fix (a second
copy of the physics, and a rebuild for every changed definition).

The production run is set up like run 0316 and uses the new binary, `lmp_mpi_phonon_2019_20261202_mod` (owner,
2026-12-04).

## Verification

### Known answer

- A Python error aborts the run.
- A half-written file is never left under the final name.

### Invariants

- Voxel counts sum to the atom count.
- 1, 2 and 8 ranks give the same output.
- On CARC, adding the fix does not change the trajectory.

### Independent implementation

- On CARC, one run of the 18,144-atom system of run 0313 writes both the in-run h5 and a full dump of the same step.
  `voxel_analysis.py` on the dump gives the same datasets.
- In the commit gate, without LAMMPS: the function is called with a stand-in for LAMMPS holding the committed
  silica–water slice, and must match `voxel_analysis.py`.

### Regression

The existing shock tests, including the pre-rework baseline, pass unchanged after the split.

### Tolerances and sources

- 1e-5 relative between the two routes: the h5 values are float32 and the dump is text.
- Expected values come from `voxel_analysis.py`, which has its own hand-computed tests.

### Slow checks

- Rank 0's part on a synthetic 10⁷-voxel grid (the 10⁹-atom grid), with time and peak memory recorded.
- On CARC, a short 32M-atom run and a short 10⁹-atom run: startup time, added time per frame, memory per rank.

### Done when

- The CARC comparison matches.
- The 10⁹-atom run has written a frame.
- One production run has gone through merge and viewer with no full trajectory.
- The READMEs' `## Verification` sections list every file and test.

## Out of scope

- Edits to `pair_usc.cpp`.
- Removing the old trajectory route. It still reads old trajectories and is the reference for the checks.
