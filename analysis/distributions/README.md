# distributions: g(r), n(r), bond angles, S(q), VDOS, MSD

| Folder | What it is |
|---|---|
| `20260608_GrNrBaSqw/` | The current Python set (freud, dynasor): `rdf_freud.py`, `bad_freud.py`, `dsf.py`, `vdos.py`, `msd.py`, `vdos_dynmat.py`. CSVs only; plots come from `jobs/pipeline/plotting/`. The `lammps_to_analysis` pipeline copies it. Own README. |
| `lammps_GrBa_ovito/` | One OVITO script for g(r), bond angles and S(q) of water. Own README. |
| `kenichi_GrNrB/` | Kenichi's Fortran `stat` code for silica: g(r) and n(r), bond angles, S(q). Documented below. |
| `water_kenichi_GrBa/` | The same Fortran code set up for water, one bond-angle run per H/O triplet. Documented below. |

## The Kenichi Fortran pipelines

Both folders run the same three steps from a run's analysis directory on the cluster:

1. `1.robust_lammps_to_input_xyz.py` converts the LAMMPS trajectory to `calculation.xyz` (per frame: atom count,
   `a b c α β γ`, then `element x y z`). In `kenichi_GrNrB/` it reads `../dump.lammpstrj`, takes the box from each
   frame, and maps types with `type_map` (edit the CONFIGURATION block). In `water_kenichi_GrBa/` it is a short older
   version reading `../all_lammps.xyz` with the box hard-coded (37.2514 Å cubic).
2. `2.xyz_split.sh` splits `calculation.xyz` into one file per frame in `pos_vel/`.
3. The `stat` program reads every frame in `pos_vel/` and writes `gr.dat`, `sq.dat` and `ba.dat`. Build it with
   `stat/excutable.sh` (loads the Intel oneAPI module and runs `make`, which compiles `stat.f90 voxels.f90 main.f90`
   with `ifx`). The cutoffs, bins and bond lengths per element pair are parameters at the top of `stat/stat.f90`, so
   changing them means recompiling.
   - `kenichi_GrNrB/`: `3.GrNrBaSq.slurm` runs `stat/a.out pos_vel` (`3.getGrNrBaSq.sh` is the interactive
     equivalent). r cut 12 Å, q cut 20 Å⁻¹, bond-angle bins in degrees.
   - `water_kenichi_GrBa/`: one executable per triplet, built with that triplet's O–H bond lengths and renamed
     `stat/a_<triplet>.out` (`h-o-h`, `h--o--h`, `o-h--o`; `--` marks a hydrogen bond). `3.run_full.sh` submits the
     three `<triplet>/3.GrNrBaSq.slurm` jobs, each renaming its `ba.dat` to `ba_<triplet>.dat`. r cut 10 Å, q cut
     10 Å⁻¹, bond-angle bins indexed by integer degree.

The two `stat/` copies (and `analysis/dynamics/src/stat/`) differ only in those parameters; `voxels.f90` is identical
in all three. The tracked `a_*.out` executables and `*.mod` files are build output (debt).

## Verification

No tests yet for the Kenichi pipelines. Untested: in `kenichi_GrNrB/`, `1.robust_lammps_to_input_xyz.py`,
`2.xyz_split.sh`, `3.getGrNrBaSq.sh`, and in `stat/`, `excutable.sh`, `main.f90`, `stat.f90`, `voxels.f90`; the
same files in `water_kenichi_GrBa/`, plus `3.run_full.sh`. They are the natural independent implementation for
plan 3's tests of `20260608_GrNrBaSqw/` (the same g(r), bond angles and S(q) from a separate code).

### Last verified

- none: no test covers this folder yet
