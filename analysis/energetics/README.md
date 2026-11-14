# energetics: reaction-energy scans along a water path

Plots of the energy of a water molecule walked toward a silicon (the frames `md_setup/water_path/generate_water_path.py`
seeds), against the O–Si distance. Each script reads one run directory; `--help` lists the options, and each module
docstring says exactly what it parses.

| File | Run type | What it does |
|---|---|---|
| `plot_pe.py` | LAMMPS scan | Reads `output_atom*/pe*.txt` (one potential energy per frame) and the setup log's O–Si distances; writes one PNG per walked water, dE relative to a reference frame by default, and `minimum_energies.csv`. |
| `plot_min_pe.py` | LAMMPS, CG-minimized | Parses each `Minimization stats:` block in `log.lammps` (final energy, stopping criterion), maps blocks to frames through the setup's `atom*/frames/manifest.csv`, and plots dE relative to frame 1 against O–Si distance. |
| `plot_sp_pe.py` | LAMMPS, single point | The same for `run 0` single points of the as-built frames; also writes `single_point_minimum_energies.csv`. |
| `plot_vasp_de.py` | VASP relaxations | One relaxation per numbered frame directory; dE = E_frame − E_slab − E_water from `--slab-energy` and `--water-energy` (which must come from the same functional, ENCUT, POTCARs and cell), so zero means water infinitely far away. Writes plots and `reaction_energies.csv`. |

## Verification

No tests yet. Untested: `plot_pe.py`, `plot_min_pe.py`, `plot_sp_pe.py`, `plot_vasp_de.py`. Each turns parsed energies
into numbers (dE, minima) as well as figures, so each needs a known-answer test on a synthetic run directory (a log
or `pe*.txt` with set energies and distances). Plan 2 moves `plotting/vasp/parse_oszicar.py` here with its tests.

### Last verified

- none: no test covers this folder yet
