# analysis: turning simulation output into numbers

Post-processing, organized by what is measured. A uv project: `pyproject.toml` declares every third-party import and
`uv.lock` pins them (`uv sync` builds `.venv`). Each folder's README lists its files and how they are verified.

| Folder | What it measures |
|---|---|
| `distributions/` | g(r) and n(r), bond-angle distributions, S(q) and S(q,ω), VDOS, MSD. `20260608_GrNrBaSqw/` is the current Python set. |
| `dynamics/` | The C++ MSD/VACF/DOS (`msd.cpp`) and hydrogen-bond correlation (`corr.cpp`) codes, their input converters and SLURM array. |
| `bonds/` | Bond breaking and forming events in water, with a flicker-immune criterion and a mechanistic classification. |
| `structure/` | Surface silanols, region density, bonds crossing box faces, shortest distances, bond-angle peak widths. |
| `energetics/` | Reaction-energy scans along a water path (LAMMPS and VASP), and the VASP MD OSZICAR parser. |
| `electronic/` | QXMD eigenvalues, wavefunction cubes and participation numbers. |
| `shock/` | Per-voxel properties of a bubble-collapse trajectory, and the jet and crater geometry. |
| `thermo/` | LAMMPS thermo logs: per-run CSVs, figures and production statistics. |
| `general/` | Box size and density for a target density. |
| `kenichi_codes/` | Inherited reference codes. |
| `testkit/` | The shared test kit: synthetic systems with known answers, LAMMPS file writers, script runners. |

## Tests

```bash
cd analysis && .venv/bin/python -m pytest          # fast tests (the default excludes @pytest.mark.slow)
cd analysis && .venv/bin/python -m pytest -m slow  # slow convergence checks
```

Tests are `test_*.py` files beside the code they test. `conftest.py` puts `analysis/` on the path and provides the
`checker` fixture (collects every failed check in a test, then fails once). Folders with tests: `bonds/`, `dynamics/` (the custom-dump converter and the diffusion aggregator),
`energetics/` (`parse_oszicar.py`), `shock/`,
`structure/` (`struct_compare.py`), `thermo/`, `testkit/`; each other folder's README says what is untested.
