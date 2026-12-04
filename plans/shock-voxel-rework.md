# Shock voxel analysis: billion-atom reader, force-virial pressure, jet tip from the rod, fixes and a conf file

**State:** approved (by the owner, 2026-11-30; amendments of 2026-12-02 and 2026-12-04 approved 2026-12-04)

Owner's decisions (2026-11-30):
- The jet moves in −x. The bubble does not touch the silica. The whole trajectory is one text file.
- Jet tip: report the bubble wall before the jet forms. After the bubble collapses, the tip is where the
  compressed water ends, found with a higher density threshold on water atoms only (silica atoms excluded). The
  tip is frozen for the one frame where the collapse happens. Tracking stops when the tip reaches the highest Si
  position.
- Smoothing is for visualization only. Each H counts for its nearest O only. Stray Si atoms are not a concern.

Owner's decisions (2026-12-02 and 2026-12-04):
- Pressure: the virial is Σ(r − r_COM)·f over the voxel's atoms, from the dumped forces. Per-atom stress is not read,
  computed or written.
- Jet tip: the 50 × 50 Å hydronium rod is the only column looked at.
- The LAMMPS potential source (`pair_usc.cpp`) is not edited.
- There is no Si at the piston face, so the silica surface is the highest Si in each column. (Checked on run 0326's
  structure: highest Si at x = 386 Å. Run 0312's structure still has Si at the piston, so `si_surface`, `si_max_x` and
  the jet-tip stop are wrong for its trajectory.)

Found on run 0312: the smallest tip over a rod as wide as the bubble is the bubble's rim, not the jet. The narrow rod
on the axis avoids this.

## Goal

- `voxel_analysis.py` handles a 10⁹-atom frame of a single-file trajectory in minutes on one node, with bounded
  memory, and no longer needs the dump sorted by x.
- It writes raw per-voxel values, with the virial from Σ(r − r_COM)·f.
- Jet tip tracking follows the rules above, in absolute coordinates.
- Hydronium counting gives each H only to its nearest O.
- The pipeline reads its settings from a gitignored `.conf` and always passes the ledger the trajectory's
  directory.
- The design notes and test comments describe the code as it is now.

## Scope

- `analysis/shock/voxel_analysis.py`
- `analysis/shock/test_voxel_analysis.py` (new; replaces `etc/test_pipeline.py`)
- `analysis/shock/etc/test_pipeline.py` (deleted; its tests move beside the code)
- `analysis/shock/merge_h5.py`
- `analysis/shock/test_merge_h5.py` (new)
- `analysis/shock/shock_vis_pyvista.py`
- `analysis/shock/test_shock_vis_smoothing.py` (new)
- `analysis/shock/plot_trajectory.py` (the jet-tip mode in the plot; the `flow_pressure` name)
- `analysis/shock/submit_voxel_pipeline.sh`
- `analysis/shock/submit_voxel_pipeline.conf.example` (new)
- `analysis/shock/voxel_analysis.slurm`
- `analysis/shock/merge_h5.slurm`
- `analysis/shock/README.md`
- `analysis/shock/etc/analysis_requirements.tx` → `analysis/shock/etc/analysis_requirements.txt`
- `analysis/shock/etc/shock_structure_analysis.txt`
- `analysis/shock/etc/shock_visualization_pseudocode.txt`
- `analysis/shock/test_output/` (deleted: stale tracked output, listed as debt)
- `analysis/testkit/data/` (two <1 MB real inputs, see Approach step 1, and the baseline h5)
- `analysis/testkit/README.md` (lists the new data files)
- `tools/tests/baselines/debt.json` (drop the entries for the deleted `test_output/` files)
- `.gitignore` (`analysis/shock/submit_voxel_pipeline.conf`, `*.frames`)

## Approach

Built in this order. Each step is one commit with its tests.

1. **Real inputs first.**
   - (a) No shock dump is available on the development machine. The regression input is therefore a slice of
     about 7k atoms across the silica–water interface of the real structure `analysis/structure/SiOH.0.lammpstrj`
     (8640 Si, 53568 O, 72576 H). It gets seeded random velocities and forces, and is sorted by x so the current
     code is valid on it. It is run through the current `voxel_analysis.py`, and both the slice and the resulting
     h5 are committed as the regression baseline. A real shock-frame slice can replace it later.
2. **Reader: sums per voxel, accumulated in any order.**
   - Columns are found by name from the `ITEM: ATOMS` line. Required: `id type x y z vx vy vz`. Forces `fx fy fz` give
     the pressure.
   - Each voxel accumulates: the atom count and O count; Σm; Σm·r (3 components); Σm·v (3); Σm·|v|²; Σ|v|; Σ|v|
     over O atoms; Σf (3); Σr·f; the Si count.
   - Σ(r − r_COM)·f is formed from sums as Σr·f − r_COM·Σf, with r_COM = Σm·r / Σm, so no second pass is needed.
     r is taken relative to the voxel's own corner before summing, so the subtraction does not lose digits at
     x ≈ 10³ Å.
   - The voxel index is found with `np.bincount` over a linear voxel index, so there is no sort and no layer
     buffer.
   - The frame's byte range is split at newlines into one piece per `multiprocessing` worker. Each worker parses
     its piece in chunks of a few million lines (`polars.read_csv`, space separator, already a dependency) into
     its own accumulators, and the parent sums them.
   - Memory is (workers + 1) × about 12 float64 × n_voxels: about 1 GB per worker for a 2000 Å cube. The worker
     count is a flag.
   - The Si surface is the highest Si x per (iy, iz) column, combined across workers with a max. `si_max_x` is the
     highest over all columns.
   - Atoms inside the hydronium rod (padded) are gathered per worker and concatenated: about 10⁶ atoms at most.
   - Rejected: keeping the sorted layer stream. It needs a sorted 10⁹-atom dump and cannot run in parallel. Also
     rejected: MPI. One node is enough at this size.
3. **Frame index for the single trajectory file.**
   - `voxel_analysis.py --index TRAJ` scans for `ITEM: TIMESTEP` in large blocks and writes `TRAJ.frames`: one
     line per frame with the timestep, byte offset and byte length.
   - `voxel_analysis.py TRAJ --frame K ...` reads only that frame's bytes.
   - `submit_voxel_pipeline.sh` builds the index if it is missing or older than the trajectory, then submits one
     array task per frame with no output yet. The file is never split or copied.
4. **Pressure.** Per voxel of volume V, everything in GPa:
   - `virial_pressure` = Σ(r_i − r_COM)·f_i / (3V), in eV/Å³ × 160.2176. This is the pre-rework definition. It uses
     LAMMPS's total forces, so every force term of the potential is in it, including `twobodyGradF`.
   - `pressure` = `virial_pressure` + Σm|v − v_COM|² / (3V). The kinetic part uses thermal velocities only (the
     pre-rework code used lab-frame velocities; the flow part now goes in `flow_pressure`).
   - `flow_pressure` = M|v_COM|² / (3V), the bulk-flow (ram) term, reported separately and not added to
     `pressure`.
   - Without forces, `virial_pressure` and `pressure` are not written and a warning is printed. Every other quantity
     is still written.
5. **No smoothing in the analysis.** Raw values are written. The jet tip and hydronium counts use raw data.
6. **Jet tip.** Only the 50 × 50 Å hydronium rod (centred on `Y_CENTER`, `Z_CENTER`) is looked at, as a single column.
   Along it from high x: water pushed by the piston, the bubble, water, the silica. The jet moves in −x.

   - **Per frame** (`voxel_analysis.py`) two things are written: `rod_water_density`, the mass of the rod's water atoms
     per 10 Å bin of x divided by the bin's volume, and `rod_si_max_x`, the highest Si in the rod. Water atoms are H,
     plus O with no Si within `SI_O_CUTOFF` = 2.0 Å.
   - **At the merge** (`merge_h5.py`) the tip is found from those, so changing a threshold never reprocesses frames.
     Each frame is scanned in −x from the top of the box to `rod_si_max_x`; empty bins behind the moving piston are
     skipped.
     - **With a gap** (a bin ≤ `JET_TIP_DENSITY_THRESHOLD`, 0.3 g/cm³, after the first dense run): the tip is the last
       bin of that run, the bubble's upper wall. Mode 1.
     - **With no gap** (the bubble has collapsed): the tip is the end of the first unbroken run of water above
       `JET_COMPRESSED_DENSITY_THRESHOLD`. Mode 2.
     - **Freeze:** the frame that first goes from mode 1 to mode 2 reports the previous frame's tip. Mode 3.
     - **Stop:** once `jet_tip_x` ≤ `si_max_x` + 1.5 bins, `jet_tip_x` is NaN and `jet_collided` is set from then on.
     - A mode-2 frame with no tip after the freeze is NaN, with a warning.
   - This replaces the per-voxel stacks, the bubble-stack selection, the circular rod and the `jet_stack_*` and 3D
     `water_density` datasets. `BUBBLE_X_CENTER` and `BUBBLE_RADIUS` are no longer needed.
7. **Hydronium: each H goes to its nearest O.**
   - H atoms are collected in the hydronium rod padded by `HYDRONIUM_PADDING`. O atoms are collected padded by
     twice that, so an H's nearest O is present even when it is outside the rod.
   - A KD-tree of O: each H queries `k=1` within `OH_CUTOFF` and is assigned only to that O.
   - A rod O with three or more assigned H is a hydronium, as today.
8. **Merge at scale.** Besides the jet tip above, `merge_h5.py` writes the crater mask frame by frame instead of
   holding a (T, nx, ny, nz) array. It refuses frames whose grid or box differs from the first.
9. **Viewer.**
   - `shock_vis_pyvista.py` takes the h5 path as an argparse argument instead of the hardcoded path, and gets a
     `main()` guard.
   - It loads one frame at a time and adds `flow_pressure`.
   - Smoothing moves here, toggled with a key, using today's NaN-aware 7-voxel filter. Empty voxels count as 0 for
     density and number density, so voids stay visible.
   - Colour ranges come from a sample of frames.
10. **Conf file.**
    - `submit_voxel_pipeline.conf.example` is tracked; `submit_voxel_pipeline.conf` is gitignored. They hold:
      - `TRAJECTORY` (replaces `DUMP_DIR` and `DUMP_GLOB`)
      - `Y_CENTER`, `Z_CENTER`
      - `JET_COMPRESSED_DENSITY_THRESHOLD`
      - the crater cutoffs and sphere centre
      - the venv (default `analysis/.venv`)
      - workers, memory and time per frame
    - The conf is read from the directory you submit from, or from `--config PATH`.
    - Outputs, logs and the pending list go under that directory, not into the repo checkout.
    - The script refuses missing or placeholder values: no threshold, a nonexistent trajectory.
11. **Ledger hook.** Both submit paths pass the trajectory's directory to the merge job. Today the merge-only
    branch passes nothing. `merge_h5.slurm` refuses to call the hook with an empty `--dir`.
12. **Docs.**
    - The design notes describe the current inputs (any atom order, the force columns, a single-file trajectory, the
      CLI arguments) and the current definitions.
    - The test comments drop the stale 0.15 threshold and the unused `JET_THRESHOLD`.
    - The README lists every file and test, the required dump command, and how to choose
      `JET_COMPRESSED_DENSITY_THRESHOLD` from a frame.

## Verification

### Known answer

- **Per voxel:** the existing 5-voxel, two-frame system, with forces. Every raw property equals the hand-computed
  value, with no smoothing. `virial_pressure` is the hand sum of (r − r_COM)·f. `flow_pressure` = M|v_COM|²/(3V); for
  the O+H voxel moving at 40 Å/ps it is nonzero, while its temperature and kinetic pressure are 0.
- **Without forces:** no `virial_pressure` or `pressure`, a warning, every other value unchanged.
- **Si surface:** a column with silica up to x = 80 Å and water above: the surface is the slab's top Si.
- **Hydronium:**
  - A single H3O+ gives 1.
  - An H shared between two O atoms at 1.15 and 1.19 Å is assigned only to the nearer O. With two other H on
    each O, the old code finds 2 hydroniums and the new code 0.
  - A rod O whose third H is in the padding is still found.
- **Jet tip:** hand-built rod density profiles with a nonzero `xlo` (−37.0 Å). Each checks the absolute x and the mode.
  1. Bubble at rest: the tip is its upper wall, mode 1. The wall advanced 30 Å: the advanced wall.
  2. Empty bins behind the piston at the top of the box: skipped, same tip.
  3. No gap, water at 1.0 g/cm³ with compressed water at 1.4 above it, threshold 1.2: the last compressed bin, mode 2.
  4. Modes [1, 1, 2, 2]: frame 2 reports frame 1's tip with mode 3, and frame 3 has its own tip.
  5. A tip within 1.5 bins of `si_max_x` in frame 4: NaN and `jet_collided` from frame 4 on.
  6. Merging again with another threshold changes the tips and nothing else.
- **Rod water density:** a bin holding silica O bonded to Si plus a few water molecules counts only the water mass.
  Atoms just outside the 50 × 50 Å rod are not counted.
- **Crater:** a synthetic Si surface carved with a spherical pit of R = 30 Å and depth 12 Å. The fitted R, depth
  and crater radius come out within half a voxel. This is the first test of `fit_sphere_constrained`.
- **Frame index:** a 3-frame trajectory with different atom counts and line lengths. The offsets match
  `str.find`, and `--frame K` gives output identical to frame K written out alone.

### Invariants

- **Atom order:** a shuffled copy of a frame gives identical datasets, which covers the sort requirement being
  gone.
- **Workers and chunks:** 1, 2 and 4 workers, and chunk sizes of about 3, 7 and 1000 lines (set in bytes), give
  identical output.
- **Translation:** shifting all atoms and the box by (+20, −10, +30) Å leaves every voxel value unchanged
  (`virial_pressure` included, since it is taken about r_COM) and
  shifts `jet_tip_x`, `si_surface`, `si_max_x` and the crater reference by exactly the shift.
- **Galilean:** adding a uniform velocity to every atom leaves `temperature`, `pressure` and `virial_pressure`
  unchanged and changes `flow_pressure` by the expected amount.
- **Mass:** Σ(density × V) equals the total dump mass.
- **One voxel:** with a single voxel holding every atom, `virial_pressure` × 3V equals Σ_i(r_i − r_COM)·f_i
  computed directly.

### Independent implementation

- A direct per-voxel loop in the test (`numpy.average` and plain sums) against the bincount reader, on a
  2,000-atom random system with random types, velocities and forces.
- Hydronium against brute-force all-pairs nearest-O assignment.

### Regression

On input 1(a), the new raw output smoothed with the old `_smooth_3d` (now in the viewer) must equal the baseline's
density, number density, temperature, speeds, `v_COM`, `voxel_type`, `si_surface` and `virial_pressure`. These are
intended changes and are excluded: `pressure` (thermal kinetic part now), `jet_tip_x` and `hydronium_count`. Any other
mismatch means the rewrite changed the physics.

### Tolerances and sources

- 1e-9 relative between reader paths (float64 summation order).
- 1e-5 relative against float32 outputs and the baseline.
- Sphere fit: half a voxel (5 Å), since surface points are binned to voxel centres in y and z.
- Sources: hand sums (analytic) and the old code (the baseline).

### Slow checks

`@pytest.mark.slow`: a synthetic 10⁷-atom dump (about 1.5 GB, in a temporary directory) measures atoms/s and
peak RSS at 1 and 8 workers. It passes if peak RSS ≤ (workers + 1) × accumulator size + 1 GB and throughput is at
least 2×10⁶ atoms/s per worker, which is under 2 minutes for a 10⁹-atom frame at 8 workers, before I/O. The
measured numbers go in the README.

### Done when

- Every test passes, and the regression matches.
- The slow check has been run once on a CARC node and its numbers recorded.
- One real production frame has been run through the pipeline from a conf file.
- `README.md` `## Verification` lists every file and test.

## Out of scope

- Stray Si atoms in the water (owner: not a concern).
- Any change to the LAMMPS potential source (`pair_usc.cpp`), including the per-atom tally of the `twobodyGradF`
  forces and the question of its 1/r factor (to be settled by a single-atom finite-difference force test,
  outside this plan).
- Tracking the jet after it reaches the silica.
- Changing the LAMMPS input scripts themselves. The README gives the required dump columns.
- `etc/shock_vis_hand.ipynb`.
