# lammps_GrBa_ovito: water g(r), bond angles and S(q) with OVITO

`1.ovito_GrBa.py` reads `../all_lammps.xyz` (LAMMPS xyz dump, types 1 = O, 2 = H) and, averaged over the last
`frame_count` frames, computes:

- partial g(r) for every pair, their neutron-weighted sum and the total g(r) → `gr.csv`
- bond-angle distributions with the bond cutoffs in `ba_cutoffs` → `ba.csv`
- partial and Faber–Ziman structure factors (Debye mode) → `sf.csv`

Edit the block marked `### CHANGE THESE PARAMETERS ###` at the top (frames, type mapping, concentrations, bins and
cutoffs) and run it with `python 1.ovito_GrBa.py` from a directory beside the trajectory. The neutron weights use
the deuterium scattering length for H.

The total-g(r) block appends the partial block's averaging modifier to its own pipeline; the one it creates
(`total_gr_averaging_modifier`) is never used. Both pipelines read the same file, so the frame window should match.

`test.py` is a scratch check of pandas column normalization, unrelated to the analysis.

## Verification

No tests yet. Untested: `1.ovito_GrBa.py`, `test.py` (despite its name, not a test of anything here).

### Last verified

- none: no test covers this folder yet
