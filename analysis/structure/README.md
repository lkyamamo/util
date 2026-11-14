# structure: structural measures of a configuration

| File | What it does |
|---|---|
| `silanol.py` | `silanol.py --local-path <trajectory or dir>`: counts surface silanols (Si–O–H) per frame with OVITO and exports the analysis artifacts. Surface silanols are those near the Si slab's extent along `--surface-axis` (`padded-extent`, flat slabs only) or bordering the medium on an alpha-shape mesh of the Si sublattice (`alpha-shape`, any shape). `silanol.ipynb` is the hand-driven version. |
| `density.py` | `density.py --local-path <dump> [--frame N]`: mass density of a box region (`--xlo` … `--zhi`) or of an OVITO expression selection in one dump frame. |
| `count_crossing_bonds.py` | `count_crossing_bonds.py <data file> --cutoff Å [--types ...] [--per-area]`: number of bonds (distance cutoff, minimum image) that cross each face of the periodic box. |
| `distance_check.py` | `distance_check.py <file> [-f frame] [--types 1=Si,2=O,3=H]`: the five shortest distances for every element pair in one frame (ASE: LAMMPS dumps, XYZ, XDATCAR), to catch overlapping atoms. |
| `full_width_half_max.py` | `calculate_fwhm()`: peak positions and FWHM of a bond-angle distribution after Gaussian smoothing. Its script part reads three water bond-angle files from a hard-coded path on the Mac. |
| `free_atoms_*.dump`, `free_atoms_*_ids.txt` | Example output of `md_setup/fix_broken_bonds/fix_broken_edge_bonds.py` (the bondless surface atoms and their OVITO selection strings). |

## Verification

No tests yet. Untested: `silanol.py`, `density.py`, `count_crossing_bonds.py`, `distance_check.py`,
`full_width_half_max.py`. Each has an easy known answer: a slab with a set number of surface silanols, a box of set
mass and volume, a lattice with a set number of bonds through each face, a pair of atoms at a set distance, and a
Gaussian of known FWHM (2√(2 ln 2) σ). Plan 2 moves `struct_compare.py` here with its tests.

### Last verified

- none: no test covers this folder yet
