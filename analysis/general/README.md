# general: box size and density calculators

| File | What it does |
|---|---|
| `box_size.py` | `python box_size.py [masses_quantities.config] [box_parameters.config]`: from a unit cell (edge lengths, atoms and masses per cell) and a supercell repeat, prints the supercell mass, atom count and current density, and the supercell edges that give the target density: a cube, or the third edge when two are fixed (`known_supercell_lengths_A`). |
| `box_size_from_data.py` | `python box_size_from_data.py <data file> [--target-density ρ ...] [--fix xy]`: the same report from an existing LAMMPS data file (counts, masses and box read with ASE; triclinic boxes handled). |
| `box_parameters.config` | `box_size.py`'s cell, repeat and target density. |
| `masses_quantities.config` | `box_size.py`'s composition: atoms per unit cell and mass in amu, one species per line. |

`jobs/pipeline/lammps_to_temperature_sweep/generate_cascade_input.py` imports both scripts to size its box. The two
`.config` files are rewritten for every system, so by the repository's conventions they should be committed as
`.example` files with the real ones gitignored.

## Verification

No tests yet. Untested: `box_size.py`, `box_size_from_data.py`. Known answers are easy: a cell of set mass and
volume has a density you can work out by hand, and the solved edge must reproduce the target density exactly.

### Last verified

- none: no test covers this folder yet
