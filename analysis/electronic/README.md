# electronic: QXMD electronic-structure post-processing

Fortran codes that read a QXMD run's output files (`qm_*.d`, `md_*.d`) from a data directory set in the source
(`odirctry`, `root_dir`) and write plain-text tables. Compile each with a Fortran compiler (no Makefile here).

| File | Reads | Writes | What it does |
|---|---|---|---|
| `eig_exocc.f` | `qm_td_eig.d`, `qm_fer.d` | `EIG.dat`, `EIG_occ-two.dat`, `EIG_occ-one.dat` | Eigenvalues relative to the Fermi energy per step, split by occupation (doubly, singly occupied). |
| `pick_config.f` | `qm_ion.d`, `md_vel.d`, `md_box.d` | `Config.dat`, `Veloc.dat` | Asks for a step number and writes the positions and velocities at that step, with the cell edges in Å. |
| `toPDBcell.f` | `qm_ion.d`, `qm_box.d` | `config.pdb` | A PDB trajectory with the lattice constants, for VMD; works for NPT runs. |
| `gcube.f90` | `qm_ion.d`, `qm_box.d`, `qm_eigv.d.<band>.<step>` | `state.<band>.<step>.cube` | Gaussian cube files of the wavefunctions for bands `ini_band` to `end_band`, every `nskip_step` steps (parameters in the module at the top). |

## Participation numbers (`Participation_numbers-v2/`)

Run in order; each step reads the previous one's output.

1. `0_dosg-region_bandids.f90` reads `qm_eig.d`, `qm_fer.d`, `qm_pda.d`, `qm_ion.d`: the electronic density of
   states with Gaussian broadening, and per band the projected weight on each atom and angular momentum
   (`elec.dat`, `bandids.dat`).
2. `1-3steps/1_contribution.f90`: `../elec.dat` → each atom's normalized contribution per band
   (`contribution_sum.dat`, `normalized_contribution_l.dat`, `normalized_contribution_atom.dat`).
3. `1-3steps/2_Participation_number.f90`: → `Participation_number.dat` (participation number per band, over all
   atoms).
4. `1-3steps/3_sort_contribution.f90`: → `normalized_contribution_atom_sort.dat`.
5. `participation_number_sort.py`: sorts `Participation_number.dat` by its third column, largest first →
   `Participation_number_sorted.dat`.

The extensionless files next to each source (`0_dosg-region_bandids`, `1_contribution`, ...) and `params.mod` are
compiled output tracked by mistake (debt).

## Verification

No tests yet. Untested: `eig_exocc.f`, `pick_config.f`, `toPDBcell.f`, `gcube.f90`, `0_dosg-region_bandids.f90`,
`1_contribution.f90`, `2_Participation_number.f90`, `3_sort_contribution.f90`, `participation_number_sort.py`. A
known-answer check is easy for the last three steps: a band fully on one atom has participation number 1, and a band
spread evenly over N atoms has N.

### Last verified

- none: no test covers this folder yet
