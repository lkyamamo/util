# Shock voxel analysis: billion-atom reader, per-atom-stress pressure, jet tip, fixes and a conf file

**State:** approved (by the owner, 2026-11-30)

Owner's decisions (2026-11-30):
- The jet moves in −x. The bubble does not touch the silica. The whole trajectory is one text file.
- Jet tip: report the bubble wall before the jet forms. After the bubble collapses, the tip is where the
  compressed water ends, found with a higher density threshold on water atoms only (silica atoms excluded). The
  tip is frozen for the one frame where the collapse happens. Tracking stops when the tip reaches the highest Si
  position.
- Pressure: per-atom stress plus a separate flow term. The current definition is dropped.
- Smoothing is for visualization only. Each H counts for its nearest O only. Stray Si atoms are not a concern.

## Goal

- `voxel_analysis.py` handles a 10⁹-atom frame of a single-file trajectory in minutes on one node, with bounded
  memory, and no longer needs the dump sorted by x.
- It writes raw per-voxel values, with pressure from LAMMPS per-atom stress.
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
- `analysis/testkit/README.md` (lists the new data files)- `tools/tests/baselines/debt.json` (drop the entries for the deleted `test_output/` files)
- `.gitignore` (`analysis/shock/submit_voxel_pipeline.conf`, `*.frames`)

## Approach

Built in this order. Each step is one commit with its tests.

1. **Real inputs first.**
   - (a) No shock dump is available on the development machine. The regression input is therefore a slice of
     about 7k atoms across the silica–water interface of the real structure `analysis/structure/SiOH.0.lammpstrj`
     (8640 Si, 53568 O, 72576 H). It gets seeded random velocities and forces, and is sorted by x so the current
     code is valid on it. It is run through the current `voxel_analysis.py`, and both the slice and the resulting
     h5 are committed as the regression baseline. A real shock-frame slice can replace it later.
   - (b) The owner supplies a small LAMMPS run (a few thousand atoms, silica and water, the same shock binary and
     its modified Vashishta pair style, `PairUSC`). It dumps `compute s all stress/atom NULL virial` as
     `c_s[1] c_s[2] c_s[3]` and logs the virial-only pressure (`compute p all pressure NULL virial`) in thermo.
     Matching the two is the independent check of the new pressure.

     **Known risk.** In `simulation/lammps/lammps_src_mod/two_body_force_code.cpp`, `twobodyGradF` adds the
     coordination-gradient forces between atoms i (or j) and their neighbours k straight to `f[][]`, with no
     `v_tally` call. LAMMPS builds per-atom virial only from tallies, so `stress/atom` would leave these forces
     out. The global virial would still include them if the pair style uses `virial_fdotr_compute`. If so, the
     check fails, by about the size of that term.

     These forces are central and equal and opposite along i–k, so the fix is one tally call per force. That is a
     LAMMPS source change and goes in its own plan (`simulation/lammps/lammps_src_mod/`). Until the check passes,
     the pressure datasets are not used for results. The rest of this plan does not depend on it.
2. **Reader: sums per voxel, accumulated in any order.**
   - Columns are found by name from the `ITEM: ATOMS` line. Required: `id type x y z vx vy vz`. Stress:
     `c_s[1] c_s[2] c_s[3]` by default, set with `--stress-columns`. Forces are no longer read.
   - Each voxel accumulates: the atom count and O count; Σm; Σm·v (3 components); Σm·|v|²; Σ|v|; Σ|v| over O
     atoms; Σ(s_xx + s_yy + s_zz); and whether the voxel contains Si.
   - The voxel index is found with `np.bincount` over a linear voxel index, so there is no sort and no layer
     buffer.
   - The frame's byte range is split at newlines into one piece per `multiprocessing` worker. Each worker parses
     its piece in chunks of a few million lines (`polars.read_csv`, space separator, already a dependency) into
     its own accumulators, and the parent sums them.
   - Memory is (workers + 1) × about 12 float64 × n_voxels: about 1 GB per worker for a 2000 Å cube. The worker
     count is a flag.
   - The Si surface (the highest Si x per (iy, iz) column) uses `np.maximum.at`, combined across workers with a
     max.
   - Atoms inside the hydronium and jet rods (padded) are gathered per worker and concatenated. That is about 10⁷
     atoms at most.
   - Rejected: keeping the sorted layer stream. It needs a sorted 10⁹-atom dump and cannot run in parallel. Also
     rejected: MPI. One node is enough at this size.
3. **Frame index for the single trajectory file.**
   - `voxel_analysis.py --index TRAJ` scans for `ITEM: TIMESTEP` in large blocks and writes `TRAJ.frames`: one
     line per frame with the timestep, byte offset and byte length.
   - `voxel_analysis.py TRAJ --frame K ...` reads only that frame's bytes.
   - `submit_voxel_pipeline.sh` builds the index if it is missing or older than the trajectory, then submits one
     array task per frame with no output yet. The file is never split or copied.
4. **Pressure.** Per voxel of volume V, everything in GPa (metal-unit stress/atom is bar·Å³, so × 1e-4):
   - `virial_pressure` = −Σ(s_xx + s_yy + s_zz) / (3V) × 1e-4
   - `pressure` = `virial_pressure` + Σm|v − v_COM|² / (3V), in eV/Å³ × 160.2176. The kinetic part uses thermal
     velocities only.
   - `flow_pressure` = M|v_COM|² / (3V), the bulk-flow (ram) term, reported separately and not added to
     `pressure`.
   - If the dump has no stress columns, the three pressure datasets are not written and a warning is printed.
     Existing trajectories then still give every other quantity.
5. **No smoothing in the analysis.** Raw values are written. The jet tip and hydronium counts use raw data.
6. **Jet tip.**

   Along x near the axis, the layers are: bulk water (high x, where the shock comes from), the bubble, the water
   between the bubble and the silica, then the silica. The jet moves in −x.

   - **Stacks.** A stack is the column of 10 Å voxels along x at one (iy, iz). The rod is every stack whose (y, z)
     centre lies within `BUBBLE_RADIUS` of the axis (`Y_CENTER`, `Z_CENTER`). Today's rod is a square; its corners
     lie outside the bubble and hold only water, so the rod becomes circular. Each stack is scanned in −x from
     `BUBBLE_X_CENTER + BUBBLE_RADIUS + 20 Å` down to that stack's Si surface.
   - **Water density.** The mass of water atoms only, divided by V, in rod voxels. Water atoms are H, plus O with
     no Si within `SI_O_CUTOFF` = 2.0 Å (a KD-tree over the rod's Si atoms, padded by 2 Å). Si and O bonded to Si
     are silica and excluded.
   - **Stack with a gap** (some voxel between the start and the Si surface has water density
     ≤ `JET_TIP_DENSITY_THRESHOLD`, 0.3 g/cm³ as today): the stack's tip is the last voxel above that threshold
     before the first gap. That is the bubble's upper wall: standing still before the shock, then driven in −x as
     the jet. This gives mode 1.
   - **Stack with no gap** (the bubble has collapsed there): from the start, find the first voxel with water
     density > `JET_COMPRESSED_DENSITY_THRESHOLD` (required in the conf, no default) and follow the unbroken run
     of such voxels in −x. The stack's tip is the last voxel of that run. This gives mode 2. If there is no such
     voxel, the stack has no tip.
   - **Per frame** (`voxel_analysis.py`): every rod stack's tip (`xlo + (ix + 0.5) · voxel_size`, ±5 Å) and mode
     (0 = no tip, 1, 2), written as `jet_stack_tip_x` and `jet_stack_mode`, plus `si_max_x` (the highest Si x in
     the frame). `jet_tip_raw_x` and `jet_tip_raw_mode` are the frame-local minimum, for inspection only.
   - **Across frames** (`merge_h5.py`, because each frame is analysed on its own):
     - **Bubble stacks:** only the stacks with a gap (mode 1) in the first frame are used. The stacks near the
       rim of the circle cross the bubble over less than one voxel, show no gap, and hold only water that the
       shock compresses.
     - **Freeze (per stack):** the frame where a stack first switches from mode 1 to mode 2 reports that stack's
       tip from the previous frame, with mode 3 (frozen). The owner expects the water may not yet look compressed
       at the moment of collapse. Freezing per stack, rather than per frame, also covers the jet piercing the
       middle stacks while the outer ones still have a gap.
     - **Frame tip:** `jet_tip_x` is the smallest tip over the bubble stacks, and `jet_tip_mode` is that stack's
       mode.
     - **Stop:** the tip has hit the highest Si once its voxel holds or touches `si_max_x`, that is once
       `jet_tip_x` ≤ `si_max_x` + 1.5 · voxel_size. That is the closest test 10 Å voxels allow. From that frame
       on, `jet_tip_x` is NaN and `jet_collided` is set.
     - A mode-2 frame with no tip after the freeze is NaN, with a warning.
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
      - `Y_CENTER`, `Z_CENTER`, `BUBBLE_X_CENTER`, `BUBBLE_RADIUS`
      - `JET_COMPRESSED_DENSITY_THRESHOLD`
      - the stress column names
      - the crater cutoffs and sphere centre
      - the venv (default `analysis/.venv`)
      - workers, memory and time per frame
    - The conf is read from the directory you submit from, or from `--config PATH`.
    - Outputs, logs and the pending list go under that directory, not into the repo checkout.
    - The script refuses missing or placeholder values: a 0 radius, no threshold, a nonexistent trajectory.
11. **Ledger hook.** Both submit paths pass the trajectory's directory to the merge job. Today the merge-only
    branch passes nothing. `merge_h5.slurm` refuses to call the hook with an empty `--dir`.
12. **Docs.**
    - The design notes describe the current inputs (any atom order, the stress columns, a single-file trajectory,
      the CLI arguments) and the current definitions.
    - The test comments drop the stale 0.15 threshold and the unused `JET_THRESHOLD`.
    - The README lists every file and test, the required dump command, and how to choose
      `JET_COMPRESSED_DENSITY_THRESHOLD` from a frame.

## Verification

### Known answer

- **Per voxel:** the existing 5-voxel, two-frame system, with stress columns added. Every raw property equals
  the hand-computed value, with no smoothing now. Pressure and virial pressure come from hand sums of the given
  stress values. `flow_pressure` = M|v_COM|²/(3V); for the O+H voxel moving at 40 Å/ps it is nonzero, while its
  temperature and kinetic pressure are 0.
- **Without stress columns:** the same frame without stress columns gives no pressure datasets, a warning, and
  every other value unchanged.
- **Hydronium:**
  - A single H3O+ gives 1.
  - An H shared between two O atoms at 1.15 and 1.19 Å is assigned only to the nearer O. With two other H on
    each O, the old code finds 2 hydroniums and the new code 0.
  - A rod O whose third H is in the padding is still found.
- **Jet tip:** hand-built frames with a nonzero `xlo` (−37.0 Å). Each checks the absolute x and the mode.
  1. Bubble at rest above a water layer: the tip is the bubble's top wall, mode 1.
  2. The centre stack's wall has advanced 30 Å while the edge stacks are at the top: the centre stack's wall.
  3. A square-corner stack outside the circular rod, holding dense water lower than the wall: ignored.
  4. No gap: water at 1.0 g/cm³ with compressed water at 1.4 above it, and a threshold of 1.2. The tip is the
     last compressed voxel, mode 2.
  5. A voxel holding silica O bonded to Si plus a few water molecules: only the water mass counts.
- **Merge, jet tip:**
  - A stack with modes [1, 1, 2, 2]: frame 2 reports frame 1's tip with mode 3, and frame 3 has its own tip.
  - The middle stack switches to mode 2 with no compressed tip yet while the outer stacks keep a higher wall:
    the frame tip stays at the middle stack's frozen wall.
  - A stack with no gap in the first frame is ignored even when it later has the lowest tip.
  - A tip within 1.5 voxels of `si_max_x` in frame 4: frames 4 onward are NaN with `jet_collided` set, even when
    a later frame has a tip above the silica.
- **Crater:** a synthetic Si surface carved with a spherical pit of R = 30 Å and depth 12 Å. The fitted R, depth
  and crater radius come out within half a voxel. This is the first test of `fit_sphere_constrained`.
- **Frame index:** a 3-frame trajectory with different atom counts and line lengths. The offsets match
  `str.find`, and `--frame K` gives output identical to frame K written out alone.

### Invariants

- **Atom order:** a shuffled copy of a frame gives identical datasets, which covers the sort requirement being
  gone.
- **Workers and chunks:** 1, 2 and 4 workers, and chunk sizes of about 3, 7 and 1000 lines (set in bytes), give
  identical output.
- **Translation:** shifting all atoms and the box by (+20, −10, +30) Å leaves every voxel value unchanged and
  shifts `jet_tip_x`, `si_surface`, `si_max_x` and the crater reference by exactly the shift.
- **Galilean:** adding a uniform velocity to every atom leaves `temperature`, `pressure` and `virial_pressure`
  unchanged and changes `flow_pressure` by the expected amount.
- **Mass:** Σ(density × V) equals the total dump mass. Σ(virial_pressure × V) equals −Σ_atoms(s_xx + s_yy +
  s_zz)/3 × 1e-4.

### Independent implementation

- A direct per-voxel loop in the test (`numpy.average` and plain sums) against the bincount reader, on a
  2,000-atom random system with random types, velocities and stresses.
- Hydronium against brute-force all-pairs nearest-O assignment.
- Pressure against LAMMPS, on input 1(b): the sum of `virial_pressure × V` over all voxels equals the logged
  virial-only pressure × box volume. Matching also shows that the build's `PairUSC` tallies its whole per-atom
  virial, including the `twobodyGradF` forces (see Approach step 1(b)).

### Regression

On input 1(a), the new raw output smoothed with the old `_smooth_3d` (now in the viewer) must equal the
baseline's density, number density, temperature, speeds, `v_COM` and `voxel_type`. These are intended changes
and are excluded: `pressure` and `virial_pressure` (new definition; the slice has no stress columns), `jet_tip_x`
and `hydronium_count`. Any other mismatch means the rewrite changed the physics.

### Tolerances and sources

- 1e-9 relative between reader paths (float64 summation order).
- 1e-5 relative against float32 outputs and the baseline.
- LAMMPS virial check: 1e-4 relative (thermo is printed to about 6 significant figures).
- Sphere fit: half a voxel (5 Å), since surface points are binned to voxel centres in y and z.
- Sources: hand sums (analytic), the old code (the baseline), and LAMMPS thermo (input 1(b)).

### Slow checks

`@pytest.mark.slow`: a synthetic 10⁷-atom dump (about 1.5 GB, in a temporary directory) measures atoms/s and
peak RSS at 1 and 8 workers. It passes if peak RSS ≤ (workers + 1) × accumulator size + 1 GB and throughput is at
least 2×10⁶ atoms/s per worker, which is under 2 minutes for a 10⁹-atom frame at 8 workers, before I/O. The
measured numbers go in the README.

### Done when

- Every test passes, and the regression matches.
- The LAMMPS virial check matches. If it fails because of the untallied `twobodyGradF` forces, this plan still
  ships, the README says the pressure is not yet valid, and the source fix gets its own plan.
- The slow check has been run once on a CARC node and its numbers recorded.
- One real production frame has been run through the pipeline from a conf file.
- `README.md` `## Verification` lists every file and test.

## Out of scope

- Stray Si atoms affecting the surface (owner: not a concern).
- Tracking the jet after it reaches the silica.
- Changing the LAMMPS input scripts themselves. The README gives the required `compute` and dump columns.
- `etc/shock_vis_hand.ipynb`.
