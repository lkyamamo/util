# plotting: the OSZICAR parser

| File | What it does |
|---|---|
| `vasp/parse_oszicar.py` | `parse_oszicar.py [OSZICAR] [--csv]`: extracts every MD step's T, E, F, E0, EK, SP and SK from an OSZICAR and prints them; `--csv` also writes `oszicar_data.csv` beside the input. |

The thermo-log scripts have moved to `analysis/thermo/`. `plans/consolidate-analysis-code.md` moves this one to
`analysis/energetics/`, after which this folder is removed.

## Verification

No tests yet. Untested: `parse_oszicar.py`. Plan 2 adds a known-answer test and a cross-check against simledger's VASP
parser.

### Last verified

- none: no test covers this folder yet
