# simulation: run folders and per-code helpers

Inputs, run folders and small helpers for each simulation code. The submit scripts every run uses are in
`jobs/slurm/`; this folder holds what is specific to one kind of run.

## LAMMPS (`lammps/`)

| File | What it does |
|---|---|
| `20260617_dielectric_multi_traj/` | Dielectric constant from many trajectory files, one MPI rank per file. `0.submit.slurm` (edit its Configuration block) runs `1.calc_mpi.py`, which computes the total dipole of every frame (each O with its two nearest H within `--cutoff`, minimum-image O–H vectors, an O without two H skipped and counted; per-rank checkpoints so a killed job resumes), then `2.dipole_std.py <dipoles> <T> <lx> <ly> <lz> [windowed\|cumulative\|hybrid\|binned]`, which turns the dipole series into ε by the fluctuation formula. `dielectric_submit.slurm` is the same job driven by environment variables, used by the temperature-sweep pipeline. |
| `20260929_dielectric_chunked/` | The manual, single-temperature version of the sweep's dielectric stages: chunked restartable NVT production, then the dipole calculation. Own README. |
| `lammps_src_mod/` | Fragments of a modified LAMMPS `PairUSC`: a two-body force and energy interpolated between two parameter sets by each atom pair's coordination numbers. Not a buildable file on its own; it was pasted into a LAMMPS source tree. |
| `input_description.py` | `python input_description.py <input> [output]`: reads a LAMMPS input script and writes a plain-language description of its setup and each phase. |
| `lammps_archive.sh` | `lammps_archive.sh <structure> <input> <dest_dir> [label]`: copies a `.data`/`.restart` into `dest_dir` and appends the input's description to that directory's `README.md` history. It looks for the describer as `lammps_describe.py` (via `LAMMPS_DESCRIBE`, beside itself, or on `PATH`); the file here is named `input_description.py`, so set `LAMMPS_DESCRIBE` to it. |
| `plot_template.py` | A five-line matplotlib example plotting `output_cnt_length.dat` (length against time). |

**Known problems with the dielectric scripts**, found while writing plan 2's tests and listed there under Findings:
`1.calc_mpi.py` sums only the molecules it can assign (each O with two H), a different quantity from LAMMPS's total
q·r, and with the opposite sign; `2.dipole_std.py` computes ε without the "1 +" of the fluctuation formula and with
rounded constants (0.18% low). Neither is fixed yet.

`1.calc_mpi.py`/`2.calc_mpi.py` and the two `dipole_std.py` copies are duplicates across the two dielectric folders;
`plans/consolidate-analysis-code.md` merges them into `analysis/dielectric/` (`struct_compare.py` and
the MSD converters have already moved to `analysis/structure/` and `analysis/dynamics/`).

## VASP (`vasp/`)

| File | What it does |
|---|---|
| `selective_dynamics.py` | Reads `2.int_nvt.data` (types 1 Si, 2 O, 3 H), freezes atoms below `--cutoff` Å along `--direction`, and writes `POSCAR_sd` with selective dynamics. `POSCAR_sd` is an example output. |
| `nose_mass.py` | Suggested Nosé thermostat mass (SMASS) for a structure at a temperature and oscillation period (Nosé, J. Chem. Phys. 81, 511 (1984)). |
| `max_cutoff.py` | The largest cutoff a periodic cell allows: the inradius of the parallelepiped spanned by three lattice vectors, read as three lines (`max_cutoff_input.txt` is an example). |

## Verification

No tests yet; nothing here is a suite in `tools/verification.json`. Untested: `1.calc_mpi.py`, `2.dipole_std.py`,
`input_description.py`, `lammps_archive.sh`, `two_body_force_code.cpp`, `two_body_potential_code.cpp`,
`plot_template.py`, `selective_dynamics.py`, `nose_mass.py`, `max_cutoff.py`. Plan 2 adds tests
for the dielectric scripts when they move into `analysis/`.

### Last verified

- none: no test covers this folder yet
