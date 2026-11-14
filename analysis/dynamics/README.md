# Dynamics / MSD workflow

## Directory layout

**Top level** (scripts and docs you edit/run):

| File | Purpose |
|------|---------|
| `msd_submit.slurm` | Slurm **job array** — one MSD run per temperature |
| `lammps_custom_to_input_xyz.py` | LAMMPS custom dump → MSD input |
| `1.robust_lammps_to_input_xyz.py` | LAMMPS dump (or plain XYZ) → MSD input, with buffered writes, for large trajectories |
| `aggregate_diffusion_vs_temperature.py` | The temperature sweep's per-temperature `msd.py` results → one CSV |
| `2.xyz_split.sh` | Split `calculation.xyz` for `qmd_corr.exe` |
| `run.sh` | Local full pipeline (convert → split → corr + MSD) |
| `README.md` | This file |

**`src/`** (C++ sources and build; not needed for routine use):

- `msd.cpp`, `corr.cpp`, `histogram.cpp`, `nbr.cpp`, `Makefile`
- `bkup/`, `stat/` — older sources and Fortran utilities

Build executables: `make -C src msd` (outputs `src/qmd_msd.exe`).  
`make -C src corr` requires the Boost module (`BOOST_ROOT`) on the cluster.

---

## `msd_submit.slurm`

Submits **one Slurm job array** so each temperature runs as its own parallel task. This is the reliable way to run several `qmd_msd.exe` jobs at once on the cluster (each array task is a separate allocation step).

### Slurm resources

| Directive | Value | Meaning |
|-----------|-------|---------|
| `--array=0-7` | 8 tasks | One task per temperature (must match `TEMPERATURES` length) |
| `--ntasks=8` | 8 | Tasks per array job (see cluster docs; MSD itself uses one core) |
| `--output=msd_%a.log` | per task | Log file per array index (`%a` = array task id) |
| `--exclusive` | node | Full node per array task |
| `--time=24:00:00` | 24 h | Wall time per array task |

### What each array task does

1. Picks a temperature: `T="${TEMPERATURES[$SLURM_ARRAY_TASK_ID]}"` (e.g. index `3` → `60` → input `60C.custom`).
2. Reads **`${INPUT_DIR}/${T}C.custom`** (default `../input_files/60C.custom` relative to the submit directory).
3. Builds **`src/qmd_msd.exe`** (`make msd` in `DYNAMICS_DIR/src`).
4. Converts the dump → **`${RUN_DIR}/msd_${T}C/${T}C_calculation.xyz`** via `lammps_custom_to_input_xyz.py`.
5. Runs **`qmd_msd.exe`** in **`msd_${T}C/`** (writes `msd.dat` and `dos.dat` there).

Array tasks do not share output directories, so nothing is overwritten between temperatures.

### What to edit before `sbatch`

At the top of `msd_submit.slurm`:

```bash
TEMPERATURES=(15 30 45 60 75 90 120 150)   # must match --array=0-7 (N temps → --array=0-(N-1))
INPUT_DIR="../input_files"
DYNAMICS_DIR="/path/to/util/analysis/dynamics"
```

Also set MSD arguments passed to `qmd_msd.exe` (if not set, the script may pass empty values — add these lines before the `qmd_msd.exe` call):

```bash
CORR_LENGTH=5000
CORR_INTERVAL=10
TIME_UNIT=2.5
MAX_FREQ=0.5
```

Keep **`#SBATCH --array=0-7`** in sync with **`TEMPERATURES`**: 8 temperatures → `--array=0-7`; 5 temperatures → `--array=0-4`, etc.

### Submit

```bash
cd /path/to/your/run_directory          # where outputs (msd_*C/) should go
sbatch /path/to/util/analysis/dynamics/msd_submit.slurm
```

- **`SLURM_SUBMIT_DIR`** becomes `RUN_DIR` (output folders `msd_15C/`, `msd_30C/`, … are created there).
- Put **`{T}C.custom`** files in `INPUT_DIR` (or adjust `INPUT_DIR` to point at your dumps).
- Set **`DYNAMICS_DIR`** to the `analysis/dynamics` folder in this repo (absolute path recommended).

### Outputs (per temperature)

```
msd_30C/
  30C_calculation.xyz
  msd.dat
  dos.dat
msd_30.log          # from msd_%a.log (array index, not temperature)
```

Check **`msd_<array_index>.log`** in the submit directory for Slurm stdout/stderr for each task.

---

## Python scripts

### `lammps_custom_to_input_xyz.py`

Converts a **standard LAMMPS custom dump** (with `ITEM: TIMESTEP`, box bounds, and `element x y z vx vy vz`) into the concatenated XYZ format expected by `qmd_msd.exe`.

- Parses each frame’s header and reads lattice parameters from `ITEM: BOX BOUNDS` (orthogonal boxes; a tilted box gets the wrong `a`, see Findings).
- Writes one output file with frames back-to-back: atom count, `a b c α β γ`, then `element x y z vx vy vz` per atom.
- Optional `type_map` if the dump uses numeric `type` instead of `element`.
- Config at top of file: `input_filename`, `output_filename`, `start_frame`, `end_frame`, `type_map`.

Used by `msd_submit.slurm` (paths passed at runtime).

### `1.robust_lammps_to_input_xyz.py`

Converts a LAMMPS dump (`ITEM:` blocks, box read from each frame) or a plain XYZ dump (box from the `FALLBACK_*`
settings) to the same format, selecting frames by timestep (`start_timestep`, `end_timestep`), mapping numeric types
through `type_map`, and refusing a dump without velocities, since every VAC and DoS column needs them. Settings are the
CONFIGURATION block at the top; it writes through a buffer, for trajectories too large to hold. Used by `run.sh`. It
replaces the old msd_code converter for standard dumps (hard-coded box, first 10000 frames skipped), whose output it
reproduces on the same dump; that converter is in git history.

### `aggregate_diffusion_vs_temperature.py`

`--entry CELSIUS:KELVIN:DIR ... --output F`: reads the newest `<date>_diffusion.csv` that `msd.py` wrote in each
per-temperature directory and writes one row per temperature (sorted), with a `D_<label>` column per element and
`D_total` last; a temperature missing a label gets a blank cell, not 0. Run by `aggregate_submit.slurm` for the
temperature sweep (`jobs/pipeline/lammps_to_temperature_sweep/`).

Fortran/plot utilities live under `src/stat/` (not part of the MSD Slurm pipeline).

---

## `qmd_msd.exe` usage

Build: `make -C src msd` → produces `src/qmd_msd.exe` (and `src/nnqmd_msd.exe` with a different atom-line format).

### Command

```bash
./src/qmd_msd.exe <trajectory.xyz> [corr_length] [corr_interval] [time_unit] [max_frequency_ev]
```

### Arguments

| Arg | Name | Units | Description |
|-----|------|-------|-------------|
| 1 | trajectory file | — | Single concatenated XYZ file (`calculation.xyz` / `{T}C_calculation.xyz`). All frames in one file. |
| 2 | `corr_length` | fs | Maximum time lag for MSD/VAC correlation. |
| 3 | `corr_interval` | fs | Spacing between new reference frames (multiple time origins). |
| 4 | `time_unit` | fs/frame | Elapsed time between consecutive MD frames in the input file. |
| 5 | `max_frequency_ev` | eV | Upper frequency limit for the DOS grid written to `dos.dat`. |

If only the trajectory file is given, defaults are derived from the number of frames (e.g. `corr_length` ≈ 75% of total trajectory time, `time_unit` = 1 fs).

### Input trajectory format (per frame)

```
<num_atoms>
<a> <b> <c> <alpha> <beta> <gamma>
<element> <x> <y> <z> <vx> <vy> <vz>
...
```

### Outputs (written to current working directory)

| File | Contents |
|------|----------|
| `msd.dat` | Time [fs], MSD and VAC per element, sample counts, truncated VAC, current correlation `Jt` |
| `dos.dat` | Frequency [meV], DOS per element, total DOS, `JDoS` |

`msd_submit.slurm` runs each temperature in its own `msd_{T}C/` subdirectory so these fixed filenames do not collide.

### Example

```bash
./src/qmd_msd.exe calculation.xyz 5000 10 2.5 0.5
```

Correlation length 5000 fs, new reference every 10 fs, 2.5 fs between frames, DOS computed up to 0.5 eV.

---

## Other sources in `src/`

| File | What it does |
|---|---|
| `corr.cpp` | `qmd_corr.exe <pos_vel dir> <corr_length fs> <corr_interval fs> <dt fs/frame>` (needs Boost): water hydrogen-bond dynamics from one XYZ file per frame (`2.xyz_split.sh` makes them). Writes the rotational correlation of the molecular vectors (`rot_corr.dat`), the H-bond pair survival probability against time, H–O–H and O–H···O angle histograms, and the H-bond distance profile (`hb_profile.dat`). |
| `nbr.cpp` | `nbr.exe <file>`: reads a neighbour-connection list (one line of neighbour indices per atom) and prints each atom's neighbour count and list. |
| `histogram.cpp` | A Boost.Histogram example (`make h`), not part of any workflow. |
| `bkup/msd.cpp`, `bkup/corr.cpp` | Older versions (`bkup/msd.cpp` differs only in the charge table). Backup copies are debt; git history has every version. |
| `stat/` | A third copy of Kenichi's Fortran `stat` code (`main.f90`, `stat.f90`, `voxels.f90`; see `analysis/distributions/README.md`) and `plot.py`, which plots its `ba-*.dat` bond-angle files. Not part of the MSD pipeline. |

## Findings

- **`lammps_custom_to_input_xyz.py` gets a tilted cell wrong.** For a triclinic box LAMMPS writes the bounding box
  (`xlo_bound xhi_bound xy`) on each `BOX BOUNDS` line, and `box_bounds_to_lattice` reads those as `xlo xhi`, so `a`
  (and through it the angles) come out wrong whenever a tilt factor is nonzero. Orthogonal boxes, which every run so far
  uses, are unaffected. Pinned by the strict `xfail` `test_triclinic_cell_lengths`; fixing it is a behavior change for
  its own plan.

## Verification

`test_lammps_custom_to_input_xyz.py` tests `lammps_custom_to_input_xyz.py`; `test_aggregate_diffusion.py` tests
`aggregate_diffusion_vs_temperature.py`. Real inputs: `testkit/data/0239_dynamics_T30C_2frames.lammpstrj` (the first
two frames of the 0239 sweep's 30 °C dynamics dump, 5184 atoms with velocities) and `testkit/data/sweep_0239/` (that
sweep's six `msd.py` results and the CSV the pipeline aggregated from them).

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_fields_in_order_whatever_the_dump_columns` | known answer | Shuffled dump columns: each atom comes out as `element x y z vx vy vz` with the values set, and the cell as `a b c 90 90 90` | 5e-7 (written precision) |
| `test_type_column_mapped_and_frame_window` | known answer | A `type` column is mapped through `type_map`; `start_frame`/`end_frame` keep exactly frames 1–2 | exact |
| `test_dump_without_velocities_is_refused` | known answer | A dump without `vx vy vz` stops with an error | n/a |
| `test_frame_ranges_join` | invariant | Frames [0, 2) then [2, end) joined equal one conversion | exact |
| `test_triclinic_cell_lengths` | known answer (strict `xfail`) | The finding above | n/a |
| `test_against_ase_on_the_real_dump` | independent implementation | ASE reads the real dump: atom counts, cell parameters, positions and elements per frame | 1e-9 Å positions; 5e-6 cell |
| `test_regression_baseline` | regression | The converted real dump hashes to `baselines/lammps_custom_to_input_xyz.json`, made before the merge | exact |
| `test_newest_file_union_of_labels_sorted` | known answer | The newest dated CSV wins; columns are the union of labels, elements alphabetical, `total` last; a missing label is blank; rows sorted by temperature | exact |
| `test_bad_entries_are_refused` | known answer | A directory without a diffusion CSV, and a malformed entry, stop it with an error | n/a |
| `test_entry_order_does_not_matter` | invariant | Reversed `--entry` order gives the same CSV | exact |
| `test_reproduces_the_real_sweep_csv` | regression | The 0239 sweep's six results aggregate to the pipeline's own `diffusion_vs_temperature.csv`, byte for byte | exact |

The merge of the old msd_code copy of the custom-dump converter (it differed only in its default file names) was
checked by running these converter tests on that copy too; they passed. The aggregator is pure parsing
with no second implementation, so it has no independent-implementation check.

Untested: `1.robust_lammps_to_input_xyz.py`, `2.xyz_split.sh`, `run.sh`, `msd.cpp`, `corr.cpp`, `nbr.cpp`,
`histogram.cpp`, and in `stat/`: `main.f90`, `stat.f90`, `voxels.f90`, `plot.py`. The old copies `bkup/msd.cpp` and
`bkup/corr.cpp` are not maintained. `analysis/distributions/20260608_GrNrBaSqw/vdos.py` and `msd.py` reproduce
`msd.cpp`'s VACF cosine transform and MSD by default, so when plan 3 tests those scripts, `msd.cpp` is their
independent implementation.

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-11-13 on top of `98ab9b2`: `python -m pytest -q -p no:anyio` in `analysis/`: 52 passed, 3 xfailed (19.1 s)
- Slow: none defined
