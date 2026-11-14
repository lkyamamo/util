# plotting: thermo log and OSZICAR parsers

| File | What it does |
|---|---|
| `lammps/thermodynamics.py` | `thermodynamics.py [--log log.lammps] [--outdir .] [--timestep ps]`: reads a LAMMPS log (`log-lammps-reader`, polars), splits it into segments wherever the step counter resets, and per segment writes `thermodynamics[_NN].csv`, one PDF and PNG per thermo quantity at single-column width, and `statistics[_NN].csv` (count, mean, std, min, max of every column over the segment's **last run block**, taken as production). `jobs/slurm/lammps_submit.slurm` runs it at the end of every job. |
| `lammps/csv_combine.py` | `csv_combine.py <input_dir> <output>`: concatenates `<N>.thermodynamics.csv` files in numeric order of N into one CSV. |
| `vasp/parse_oszicar.py` | `parse_oszicar.py [OSZICAR] [--csv]`: extracts every MD step's T, E, F, E0, EK, SP and SK from an OSZICAR and prints them; `--csv` also writes `oszicar_data.csv` beside the input. |

`plans/consolidate-analysis-code.md` moves these into `analysis/thermo/` and `analysis/energetics/`, after which
this folder is removed.

## Verification

No tests yet. Untested: `thermodynamics.py`, `csv_combine.py`, `parse_oszicar.py`. Plan 2 adds known-answer tests
and cross-checks against simledger's LAMMPS and VASP parsers.

### Last verified

- none: no test covers this folder yet
