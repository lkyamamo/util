# kenichi_codes: inherited reference codes

Codes inherited from the group, kept as references. The maintained versions live elsewhere.

| File | What it is |
|---|---|
| `msd.cpp` | A 2023 version of the MSD/VACF/DOS code that became `analysis/dynamics/src/msd.cpp`; its charge table also covers N, Na, Li, K and Si. Use the `analysis/dynamics/` copy. |
| `msd` | A macOS (arm64) build of it, tracked by mistake (debt). |
| `test_msd_dos_input.cpp` | The XYZ frame reader from `msd.cpp` on its own, printing each frame's lattice, for checking an input file parses. It has no `main()`, so it does not build by itself. |
| `velocity_autocorrelation.cpp` | A comment-only outline of a VACF loop; no code. |
| `dosg-region3.f90` | Electronic density of states from QXMD output (Y. Uchida, 2017), optionally weighted by the atom ratio (`lmulti`). `analysis/electronic/Participation_numbers-v2/0_dosg-region_bandids.f90` grew from it. |

## Verification

No tests; these are references, not maintained code. Untested: `msd.cpp`, `test_msd_dos_input.cpp`,
`velocity_autocorrelation.cpp`, `dosg-region3.f90`.

### Last verified

- none: reference code, not tested
