# create_bubble: carve a bubble into silica/water

Removes every atom inside a sphere from a LAMMPS data file, then removes the orphaned water atoms left at the
boundary so the system is neutral again (1 O : 2 H). Written for `atom_style atomic`, which has no molecule IDs, so
LAMMPS cannot delete whole molecules itself.

| File | What it does |
|---|---|
| `run_bubble.sh` | The SLURM job: runs the three steps below in order. Edit the config block at the top (input/output names, centre, radius, shell thickness, atom types, `lmp`, `VENV_DIR`) and submit it from the directory holding the input file. |
| `generate_lammps_script.py` | Step 1: writes the LAMMPS input that reads the data file, deletes the atoms in the sphere and writes the result. Does not run LAMMPS. |
| (LAMMPS) | Step 2: `run_bubble.sh` runs the generated script with `srun`. |
| `cleanup_orphan_atoms.py` | Step 3: compares O and H counts before and after, then removes the most isolated shell H (or O) atoms, by nearest-neighbour distance, until the 1:2 ratio is back; renumbers IDs and rewrites the data file. |
| `lammps_utils.py` | Header reading and per-type atom counts shared by the two scripts. |
| `PERFORMANCE.md` | Memory and time of the cleanup step at 12 M atoms, and what to change if that becomes a problem. |
| `atomic_h_cleanup_4ce24603.plan.md` | The design plan this workflow was built from (all steps completed). |

## Verification

No tests yet. Untested: `run_bubble.sh`, `generate_lammps_script.py`, `cleanup_orphan_atoms.py`, `lammps_utils.py`.
The gate checks syntax only.

### Last verified

- none: no test covers this folder yet
