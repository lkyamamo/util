# structure: structural measures of a configuration

| File | What it does |
|---|---|
| `silanol.py` | `silanol.py --local-path <trajectory or dir>`: counts surface silanols (Si–O–H) per frame with OVITO and exports the analysis artifacts. Surface silanols are those near the Si slab's extent along `--surface-axis` (`padded-extent`, flat slabs only) or bordering the medium on an alpha-shape mesh of the Si sublattice (`alpha-shape`, any shape). `silanol.ipynb` is the hand-driven version. |
| `density.py` | `density.py --local-path <dump> [--frame N]`: mass density of a box region (`--xlo` … `--zhi`) or of an OVITO expression selection in one dump frame. |
| `count_crossing_bonds.py` | `count_crossing_bonds.py <data file> --cutoff Å [--types ...] [--per-area]`: number of bonds (distance cutoff, minimum image) that cross each face of the periodic box. |
| `distance_check.py` | `distance_check.py <file> [-f frame] [--types 1=Si,2=O,3=H]`: the five shortest distances for every element pair in one frame (ASE: LAMMPS dumps, XYZ, XDATCAR), to catch overlapping atoms. |
| `struct_compare.py` | `struct_compare.py <orig.data> <cg.data> [--output F \| --no-export]`: compares a structure with its CG-relaxed version (pymatgen, atoms matched by ID): volume and ΔV/V, lattice parameters, the center-of-mass shift (reported, not removed), the MSD and mean displacement under the original cell's minimum image, per-species MSD and the five most displaced atoms. Writes `structure_comparison.txt` unless `--no-export`. |
| `full_width_half_max.py` | `calculate_fwhm()`: peak positions and FWHM of a bond-angle distribution after Gaussian smoothing. Its script part reads three water bond-angle files from a hard-coded path on the Mac. |
| `free_atoms_*.dump`, `free_atoms_*_ids.txt` | Example output of `md_setup/fix_broken_bonds/fix_broken_edge_bonds.py` (the bondless surface atoms and their OVITO selection strings). |

## Findings

- **`struct_compare.py` mislabels species when atom 1 is not type 1.** It maps LAMMPS type t to the species of the
  t-th *atom* (`orig.species[t - 1]`), not of type t. On the real pair from run 0271 (8 Si, 16 O, first atom an O)
  the report says 8 O and 16 Si, so the per-species MSDs, the top-five labels and the masses behind the COM
  diagnostic are swapped. Volume, lattice parameters and the total MSD are unaffected. Pinned by the strict `xfail`
  `test_species_follow_types_whatever_the_atom_order` and by the baseline's note; fixing it is a behavior change for
  its own plan.

## Verification

`test_struct_compare.py` tests `struct_compare.py`. The real pair is `testkit/data/0271_start.data` and
`0271_final.data` (run 0271 of `20260825_locked`: a 24-atom silica cluster before and after CG minimization).

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_set_displacements_with_one_across_the_boundary` | known answer | Set per-atom displacements, one crossing the periodic boundary: `compute_displacements` returns each \|d\| and the mass-weighted COM shift; the report's MSD, mean displacement, ΔV/V = 0 and per-species MSD and counts | 1e-12 (function); the report's printed precision |
| `test_set_strain` | known answer | A 2% strain along x: ΔV/V = 0.02, a scaled and b unchanged, MSD = s²⟨x²⟩ | printed precision |
| `test_self_comparison_and_swap` | invariant | A structure against itself gives MSD and ΔV/V of exactly 0; swapping the pair flips the sign of ΔV/V, with (1 + x)(1 + y) = 1 | exact; 1e-4 |
| `test_species_follow_types_whatever_the_atom_order` | known answer (strict `xfail`) | The finding above | n/a |
| `test_against_ase` | independent implementation | On the real pair: ASE's volumes and cell parameters, and per-atom minimum-image displacements from ASE's `find_mic` | 1e-10 Å (displacements); printed precision |
| `test_regression_baseline` | regression | The real pair's report (volumes, ΔV/V, MSD, mean displacement, per-species rows) equals `baselines/struct_compare.json`, made by the script before it moved here | exact (printed values) |

Untested: `silanol.py`, `density.py`, `count_crossing_bonds.py`, `distance_check.py`, `full_width_half_max.py`. Each
has an easy known answer: a slab with a set number of surface silanols, a box of set mass and volume, a lattice with a
set number of bonds through each face, a pair of atoms at a set distance, and a Gaussian of known FWHM
(2√(2 ln 2) σ).

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-11-13 on top of `a856d79`: `python -m pytest -q -p no:anyio` in `analysis/`: 42 passed, 2 xfailed (19.1 s)
- Slow: none defined
