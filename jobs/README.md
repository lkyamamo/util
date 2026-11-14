# jobs: running on the cluster

Everything that submits, chains or tracks jobs on endeavour (SLURM; one PBS script for another machine). Each
pipeline reads a gitignored `.conf` copied from its committed `.conf.example`.

## Base submit scripts (`slurm/`)

Each runs one code in the submit directory and, at the end, calls `simledger hook run` with the exit code (never
failing the job if that call fails). The LAMMPS ones symlink the canonical inputs from `../input_files/` into the
run directory, and take the binary from `LMP_BIN` (default under `/home1/lkyamamo/executables/lammps/`).

| File | What it runs |
|---|---|
| `lammps_submit.slurm` | A LAMMPS run with the phonon build, passing pipeline variables through as `-var`; afterwards `analysis/thermo/thermodynamics.py` plots the thermo log into `postprocess/`, with `analysis_commit.txt` recording the commit it came from. Stage 1 of `pipeline/lammps_to_analysis/`. |
| `lammps_dielectric_submit.slurm` | Chunked, restartable NVT dielectric production (reads `chunks_done.txt` to resume). Used by the temperature sweep. |
| `lammps_cascade_submit.slurm` | The temperature sweep's single thermalization cascade. |
| `vasp_submit.slurm`, `vasp_643std_submit.slurm` | VASP (`vasp_std`); they differ in the PMIx version `srun` uses. |
| `run.slurm` | A minimal LAMMPS test job (`test.lammps`, 64 ranks). |
| `allegro.pbs` | Allegro/NequIP training (`nequip-train`) on a PBS machine; not used on endeavour. |

Other workflow-specific SLURM scripts live with their workflow: `analysis/distributions/*/`,
`analysis/dynamics/msd_submit.slurm`, `analysis/shock/*.slurm`, `simulation/lammps/2026*/`, `visualization/*.slurm`.

## Pipelines (`pipeline/`)

| Folder | What it does |
|---|---|
| `lammps_to_analysis/` | `submit_pipeline.sh`, run from a LAMMPS run directory (its basename is the run id): submits the LAMMPS setup+trajectory job, then the distribution analysis (rdf, bad, dsf, vdos, msd, optionally vdos_dynmat) into `<run_id>_distribution_analysis/` with `--dependency=afterok`, then the plots. `submit_pipeline_local.sh` runs the same stages locally with `mpirun` and plain Python. The LAMMPS inputs are `OH-therm.input` (water: cubic ice deformed to density, heated to 400 K, held at 303 K) and
`b-SiO-therm.input` (silica glass: beta-cristobalite melted at 2700 K and quenched to 300 K); they write a structural dump and a separate high-frequency dynamics dump, and optionally a dynamical matrix (`RUN_DYNMAT=1`). Every setting is in `submit_pipeline.conf` and has a flag that overrides it (`--help`). |
| `lammps_to_temperature_sweep/` | `submit_temperature_sweep.sh`, run from a sweep directory: one cascade job (`generate_cascade_input.py` writes its input from `OH-cascade-preamble.input`: deform to density, ramp to the top temperature, descend, write `thermalized_T<C>.data` at each stop), then per temperature a dielectric production and dipole calculation (`dielectric-production.input`, the scripts from `simulation/lammps/20260617_dielectric_multi_traj/`) and/or an MSD job, then `aggregate_submit.slurm` once per route, running `aggregate_dielectric_vs_temperature.py` (ε per temperature from each `summary.txt`) or `analysis/dynamics/aggregate_diffusion_vs_temperature.py` (D per temperature from each `<date>_diffusion.csv`) into one CSV. |
| `plotting/` | Turns an analysis directory's CSVs into figures. Own README. |

**Known problem:** with `--skip-cascade`, the box edge passed to the dielectric calculation is still solved from
`STARTING_STRUCTURE` and `REPLICATE`, not from the structures the run actually uses. Sweep 0303 solved it for the
24-atom `ICE_CUBIC.data` (6.2086 Å) while running 5184-atom structures (37.2514 Å), so its
`dielectric_vs_temperature.csv` is 216× too high. Pass `--la/--lb/--lc` (or matching starting settings) until this is
fixed; see `plans/consolidate-analysis-code.md`, Findings.

`generate_cascade_input.py` imports `analysis/general/box_size.py` and `box_size_from_data.py` (through
`--repo-root`) to size the box for the target density.

## Ledger and cluster helpers

- `ledger/`: `simledger`, the read-only run ledger (SQLite + Markdown cards). Own README and tests.
- `carc/sinfo2_command.sh`: one `sinfo` line listing every node's partition, state, CPUs, memory and GPUs.

## Verification

`ledger/` is tested (its README). The rest has no tests: the gate checks syntax (`bash -n` for shell and SLURM
scripts, compilation for Python). Untested: `submit_pipeline.sh`, `submit_pipeline_local.sh`,
`submit_temperature_sweep.sh`, `generate_cascade_input.py`, `aggregate_dielectric_vs_temperature.py`,
`sinfo2_command.sh`. The diffusion aggregator has moved to `analysis/dynamics/` with its tests; plan 2 moves the
dielectric one to `analysis/dielectric/`.

### Last verified

- none: no test covers this folder yet (for `ledger/`, see its README). Last change checked by the gate's `bash -n`
  only: `submit_temperature_sweep.sh` taking the diffusion aggregator from `analysis/dynamics/` (2026-11-13).
