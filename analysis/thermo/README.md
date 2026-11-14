# thermo: LAMMPS thermo logs

| File | What it does |
|---|---|
| `thermodynamics.py` | `thermodynamics.py [--log log.lammps] [--outdir .] [--timestep ps]`: reads every thermo block of a LAMMPS log (`log-lammps-reader`, polars) and groups them into segments, starting a new one wherever a block's first step is not after the previous block's last. Per segment it writes `thermodynamics[_NN].csv` (all rows), a PDF and PNG of temperature and total energy at single-column width, and `statistics[_NN].csv`: count, mean, sample std, min and max of every column over the segment's **last block**, taken as production. The `_NN` suffix appears only when there is more than one segment. `jobs/slurm/lammps_submit.slurm` copies it into each run's `postprocess/` and runs it at the end of every job. |
| `csv_combine.py` | `csv_combine.py <input_dir> <output>`: concatenates `<N>.thermodynamics.csv` files in numeric order of N, with one header; empty files are skipped and any other `*.thermodynamics.csv` name is an error. |

## Findings

- **A continued run is split as if the step counter had been reset.** LAMMPS prints the boundary step again at the
  start of the next `run`, and the segment test is `first step <= previous last step`, so two consecutive runs with no
  `reset_timestep` come out as two segments (`_01`, `_02`). The statistics are the same, since each is over the last
  block either way; only the file names and the concatenated CSV differ. Pinned by the strict `xfail`
  `test_continued_run_stays_in_one_segment`, which starts failing when this is fixed (a behavior change for its own
  plan).

## Verification

`test_thermodynamics.py` tests `thermodynamics.py`; `test_csv_combine.py` tests `csv_combine.py` (and runs
`thermodynamics.py` to make its real input). The real log is `testkit/data/0304_log.lammps` (run 0304 of
`20260825_locked`: 100,000 steps, then 50,000 more).

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_single_segment_rows_and_last_block_statistics` | known answer | Two blocks with increasing steps, every value set in the test: all rows in one CSV; count, mean, sample std, min, max of every column over the last block only, worked out directly; both figures written | 1e-9 |
| `test_reset_timestep_starts_a_new_segment` | known answer | A step counter that goes back to 0 gives `_01`/`_02` files, each with its own rows and statistics | 1e-9 |
| `test_continued_run_stays_in_one_segment` | known answer (strict `xfail`) | The finding above | n/a |
| `test_statistics_ignore_earlier_blocks_and_timestep` | invariant | Changing the earlier block, or passing `--timestep`, leaves `statistics.csv` byte-identical | exact |
| `test_against_simledger_parser` | independent implementation | simledger's LAMMPS parser on the real log: per run, the row count, each column's first and last value, and its second-half mean recomputed from the CSV rows | exact; mean 1e-9 relative |
| `test_regression_baseline` | regression | The real log's `statistics_01.csv` and `statistics_02.csv` equal `baselines/thermodynamics.json` (made by the script before it moved here) | 1e-12 relative |
| `test_numeric_order_one_header_empty_file_skipped` | known answer | `1, 2, 10` ordering (not lexical), one header, empty file skipped, other names ignored | exact |
| `test_creation_order_does_not_matter` | invariant | The same files created in a different order give the same output | exact |
| `test_unnumbered_name_is_refused` | known answer | `run.thermodynamics.csv` stops it with an error | n/a |
| `test_real_per_run_csvs_round_trip` | regression | The real log's two per-run CSVs combined: same header, every row, in order | exact |

- **Not tested:** the figures' appearance (only that they are written). `csv_combine.py` has no independent
  implementation; it is a concatenation, checked exactly.
- Plan 2 listed an invariant over `log.lammps.resumeN` splits; the script reads one log, so the invariant tested is
  the one it can have (statistics depend only on the last block).

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-11-13 on top of `23d5e9e`: `python -m pytest -q -p no:anyio` in `analysis/`: 31 passed, 1 xfailed (15.6 s)
- Slow: none defined
