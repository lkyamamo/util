# util

Research workflows for molecular dynamics of silica and water: building systems, running LAMMPS, VASP and QXMD
on the USC CARC cluster (endeavour), tracking the runs, turning their output into numbers and figures, and moving
the data to the NAS. Also, unrelated, coursework grading tools.

The repository is organized by workflow stage, not as one installable package. Most code runs on the cluster from
`/home1/lkyamamo/util`; the Mac checkout is for editing, plotting and visualization. Each folder's README says what
its files do and how they are verified. `CLAUDE.md` has the development rules, and `tools/README.md` the commit
gate that enforces them.

## What is where

| Stage | Folder | What it does |
|---|---|---|
| Build | `md_setup/` | Build MD inputs: carve bubbles into silica/water (`create_bubble/`), walk a water molecule toward a silicon or through a silica ring (`water_path/`, `ring_path/`), place atoms by hand, mirror or rotate a structure, shift dangling surface atoms. Shared I/O in `lammps_data.py` and `structure_io.py`. |
| Build | `starting-structures/` | Reference crystals (alpha- and beta-cristobalite, cubic ice) as LAMMPS data files. |
| Run | `simulation/` | Run folders and helpers per code: the dielectric production runs, LAMMPS source modifications, the MSD input converters, a LAMMPS input describer and archiver, VASP POSCAR/INCAR helpers. |
| Run | `jobs/` | Submitting and tracking cluster jobs: base SLURM/PBS scripts (`slurm/`), multi-stage sbatch pipelines (`pipeline/`), the run ledger `simledger` (`ledger/`), cluster one-liners (`carc/`). |
| Analyze | `analysis/` | Post-processing, by what is measured: distributions (g(r), bond angles, S(q), VDOS, MSD), dynamics (C++ MSD/VACF/correlation codes), bond events, structure, energetics, electronic structure (QXMD participation numbers), shock voxel analysis, box size and density calculators, thermo logs (`analysis/thermo/thermodynamics.py` runs at the end of every `jobs/slurm/lammps_submit.slurm` job). Its `testkit/` is the shared test kit. |
| Look | `visualization/` | OVITO renders: camera orbits, reaction-path GIFs, a bounding-box subsetter for large trajectories. |
| Store | `NAS/` | HPC → NAS transfer. `NAS/pipeline/nas.sh` is current; `NAS/legacy/` is superseded. |
| Other | `grading/` | Coursework grading automation, unrelated to the research code. |
| Rules | `tools/`, `plans/`, `.githooks/`, `.github/` | The commit gate, the plans for work in progress, the git hooks and CI. |

## Common workflows

- **Run a LAMMPS job, then analyze it.** From the run directory, `jobs/pipeline/lammps_to_analysis/submit_pipeline.sh`
  submits the LAMMPS job (`jobs/slurm/lammps_submit.slurm`), then the distribution analysis
  (`analysis/distributions/20260608_GrNrBaSqw/`) on its dumps, then the plots (`jobs/pipeline/plotting/`).
- **Temperature sweep.** `jobs/pipeline/lammps_to_temperature_sweep/submit_temperature_sweep.sh` runs one
  thermalization cascade, then per-temperature diffusion and dielectric calculations, then one CSV per route.
- **MSD and VDOS with the C++ code.** LAMMPS custom dump → `analysis/dynamics/lammps_custom_to_input_xyz.py` →
  `calculation.xyz` → `analysis/dynamics/src/qmd_msd.exe` (build with `make -C analysis/dynamics/src msd`; `corr`
  needs Boost). `analysis/dynamics/msd_submit.slurm` runs one temperature per array task.
- **Track runs.** `simledger scan` records every run, its inputs and its results (`jobs/ledger/README.md`). The
  SLURM scripts call its hook at the end of each job.
- **Move data to the NAS.** `cd NAS/pipeline && ./nas.sh sync` (`--skip-trajectory` defers bulk trajectories,
  `--dry-run` rehearses, `./nas.sh status` shows where each directory stands).

## How things are verified

Code in `analysis/`, `jobs/ledger/` and `tools/` is tested; every analysis script must be run by a test (the scripts
not yet covered are listed as debt). Each
folder README has a `## Verification` section naming every code file and the tests of it, and a `### Last verified`
block with the last run that verified it (or "none" where no test exists yet). Pre-push and CI run every fast suite;
CI runs the slow checks nightly.

## Things to know

- Many older scripts assume they are run from a particular working directory, with paths relative to it, and set
  their inputs in a block at the top of the file. Each folder README says which.
- Several folders are workflow snapshots (SLURM scripts, example inputs, notebooks) rather than reusable libraries.
  The notebooks beside scripts (`analysis/structure/silanol.ipynb`, `analysis/shock/etc/shock_vis_hand.ipynb`,
  `md_setup/fix_broken_bonds/fix_broken_edge_bonds.ipynb`)
  are hand-driven versions of the same workflow and are often its most current how-to; nothing tests them.
- Some code is duplicated across folders (the Kenichi Fortran `stat/` codes, the dielectric scripts). The gate lists
  every copy as debt; `plans/consolidate-analysis-code.md` merges the dielectric ones next (the MSD converters are
  already merged).
- Testing has turned up defects in code that was already in use. Each is pinned by a strict `xfail` test and listed
  under its folder README's Findings until a plan fixes it; the dielectric ones are in
  `plans/consolidate-analysis-code.md`.
