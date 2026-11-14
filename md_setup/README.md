# md_setup: building MD inputs

Scripts that build or edit starting structures (LAMMPS data files, and VASP POSCARs where noted) before a run. A uv
project (`pyproject.toml`, `uv.lock`); on the cluster the scripts run from `/home1/lkyamamo/util/md_setup/.venv`.
Every script documents its algorithm and flags in its module docstring; `--help` prints the flags.

| File | What it does |
|---|---|
| `lammps_data.py` | Shared LAMMPS data-file layer over pymatgen's `LammpsData`: detects the atom style, keeps the Atoms columns consistent, wraps new positions under PBC with image flags, minimum-image distances, and restores the header line and `Atoms # <style>` comment pymatgen drops. Used by `hand_place/`, `ring_path/`. |
| `structure_io.py` | Format-blind layer over an ASE `Atoms`: reads, edits and writes LAMMPS data files and VASP POSCARs, so a caller picks the format at run time. Used by `water_path/`. |
| `create_bubble/` | Carve a spherical bubble out of a silica/water system and restore neutrality. Own README. |
| `water_path/generate_water_path.py` | Hydrolysis path seeds: places a water in a pore and walks its oxygen toward a chosen silicon, one structure per step (`--format lammps` or `poscar`, the same format in and out). Each file is the start of its own constrained run. |
| `water_path/water_geometry.py` | The rigid water molecule as vectors: builds the two O→H offsets, aims them along a path and rolls them about it. No file I/O; shared with `ring_path/`. |
| `ring_path/ring_geometry.py` | Geometry of one Si–O ring (unwrapped, in ring order): centre, normal, pucker, eccentricity, radius, the aperture of a line through it. |
| `ring_path/analyze_rings.py` | Measures every ring and writes one CSV row per ring (size, pucker, eccentricity, radius, aperture, path axis, overlap with smaller rings), so representatives are picked from a distribution. |
| `ring_path/build_ring_cluster.py` | Turns a ring into a neutral Si_n O_2n cluster for vacuum calculations, adding the n oxygens from the silicons' own bonds in the source structure. |
| `ring_path/generate_ring_path.py` | Ring permeation seeds: walks a rigid water along a straight line through a ring's centre, one LAMMPS data file per step. |
| `ring_path/water_placement.py` | Puts a water into a LAMMPS data file through `lammps_data`: resolves types, adds the three atoms, reports near clashes. |
| `ring_path/setup_survey.py` | Builds the classical single-point survey: every ring at every roll, water walked through by `displace_atoms` between `run 0` calls. Writes one start structure per case, the shard lists, `in.survey` and `submit_survey.slurm`. |
| `ring_path/collect_survey.py` | Joins the LAMMPS energies back onto the cases, turns each path into a barrier dE(s) = E(s) − E(first frame), and picks a representative ring per size (`representatives.csv`). |
| `ring_path/plot_ring_paths.py` | Survey figures from `collect_survey.py`'s CSVs: per-size path overlays, an energy surface over ring radius and distance, and its heatmap. |
| `ring_path/setup_vasp_paths.py` | Converts each representative ring's path, at its best roll, into one POSCAR per frame, so the same single points run in DFT. |
| `hand_place/hand_place_atoms.py` | Adds atoms at offsets from existing atoms (for example an H on a surface O to make a silanol). Placements are the `PLACEMENTS` list in the file. |
| `system_transformations/mirror_lammps.py` | Mirrors a data file across `xy`, `xz` and/or `yz` planes (positions, image flags, velocities) and shifts the box to start at 0. |
| `system_transformations/rotate_lammps.py` | Rotates a data file +90° about y and shifts the box to start at 0. |
| `fix_broken_bonds/fix_broken_edge_bonds.py` | Finds bondless atoms at the top and bottom of a non-periodic slab (OVITO), writes them as dumps and OVITO selection strings, and writes `<stem>_shifted.data` with them moved inward. `fix_broken_edge_bonds.ipynb` is the hand-driven version. |

The ring tools read per-ring data files written by `silica_rings_to_lammps.py`, which is not in this repository.

**Ring survey order:** `analyze_rings.py` → `build_ring_cluster.py` → `setup_survey.py` → `sbatch submit_survey.slurm`
→ `collect_survey.py` → `plot_ring_paths.py`, and `setup_vasp_paths.py` for the DFT follow-up.

## Verification

No tests yet. Nothing in `md_setup/` is run by a test, and it is not a suite in `tools/verification.json`, so the
gate checks syntax only. Untested: `lammps_data.py`, `structure_io.py`, `generate_water_path.py`,
`water_geometry.py`, `ring_geometry.py`, `analyze_rings.py`, `build_ring_cluster.py`, `generate_ring_path.py`,
`water_placement.py`, `setup_survey.py`, `collect_survey.py`, `plot_ring_paths.py`, `setup_vasp_paths.py`,
`hand_place_atoms.py`, `mirror_lammps.py`, `rotate_lammps.py`, `fix_broken_edge_bonds.py`.

### Last verified

- none: no test covers this folder yet
