# energetics: reaction-energy scans along a water path

Plots of the energy of a water molecule walked toward a silicon (the frames `md_setup/water_path/generate_water_path.py`
seeds), against the O–Si distance. Each script reads one run directory; `--help` lists the options, and each module
docstring says exactly what it parses.

| File | Run type | What it does |
|---|---|---|
| `plot_pe.py` | LAMMPS scan | Reads `output_atom*/pe*.txt` (one potential energy per frame) and the setup log's O–Si distances; writes one PNG per walked water, dE relative to a reference frame by default, and `minimum_energies.csv`. |
| `plot_min_pe.py` | LAMMPS, CG-minimized | Parses each `Minimization stats:` block in `log.lammps` (final energy, stopping criterion), maps blocks to frames through the setup's `atom*/frames/manifest.csv`, and plots dE relative to frame 1 against O–Si distance. |
| `plot_sp_pe.py` | LAMMPS, single point | The same for `run 0` single points of the as-built frames; also writes `single_point_minimum_energies.csv`. |
| `parse_oszicar.py` | VASP MD | `parse_oszicar.py [OSZICAR] [--csv]`: every MD step's T, E, F, E0, EK, SP and SK from an OSZICAR, printed; `--csv` also writes `oszicar_data.csv` beside the input. A line counts only if it carries all eight fields, as VASP writes them under a Nosé thermostat; a relaxation OSZICAR (no `T=`) is an error. |
| `plot_vasp_de.py` | VASP relaxations | One relaxation per numbered frame directory; dE = E_frame − E_slab − E_water from `--slab-energy` and `--water-energy` (which must come from the same functional, ENCUT, POTCARs and cell), so zero means water infinitely far away. Writes plots and `reaction_energies.csv`. |

`plot_vasp_de.py` has its own `parse_oszicar()` for relaxation traces (F, E0, dE per ionic step); with
simledger's, that makes three OSZICAR parsers in the repository.

## Verification

`test_parse_oszicar.py` tests `parse_oszicar.py`. The real file is `testkit/data/0295_OSZICAR` (run
`vasp-interface-0295` of `20260825_locked`: 300 MD steps, Nosé–Hoover at about 300 K).

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_every_ionic_step_read` | known answer | An OSZICAR written by `testkit.vasp_io.write_oszicar` with every value set: each step's number and all seven fields | the written precision (1e-5 relative) |
| `test_cli_csv_matches_the_function` | known answer | `--csv` writes the same values the function returns | exact |
| `test_relaxation_without_temperatures_is_refused` | known answer | An OSZICAR with no `T=` lines exits with "No timestep data found" | n/a |
| `test_electronic_lines_do_not_matter` | invariant | 1 or 40 electronic iterations per step give the same parse | exact |
| `test_against_simledger_parsers` | independent implementation | simledger's VASP parsers on the real file: last step number, F, E0 and T; MD step count; second-half mean T | exact; mean 1e-9 |
| `test_regression_baseline` | regression | The real file's step count, first and last steps and the means of T, E, F, E0, EK equal `baselines/parse_oszicar.json` (made by the script before it moved here) | exact; means 1e-12 relative |

Untested: `plot_pe.py`, `plot_min_pe.py`, `plot_sp_pe.py`, `plot_vasp_de.py`. Each turns parsed energies into numbers
(dE, minima) as well as figures, so each needs a known-answer test on a synthetic run directory (a log or `pe*.txt`
with set energies and distances).

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-11-13 on top of `dbb888c`: `python -m pytest -q -p no:anyio` in `analysis/`: 37 passed, 1 xfailed (16.0 s)
- Slow: none defined
