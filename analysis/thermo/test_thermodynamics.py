"""test_thermodynamics.py — verification of thermodynamics.py.

Run:  pytest thermo/test_thermodynamics.py   (from analysis/)

Known answer: synthetic logs whose thermo rows are set in the test, so the CSV rows, the segmenting and the
statistics over each segment's last run block are known exactly. Independent implementation: simledger's LAMMPS
parser reads the same real log (testkit/data/0304_log.lammps). Regression: the statistics on that log are pinned in
baselines/thermodynamics.json.
"""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest

from testkit import ledger_parser, run_script
from testkit.lammps_io import write_log

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "thermodynamics.py"
FIXTURE = HERE.parent / "testkit" / "data" / "0304_log.lammps"
BASELINE = HERE / "baselines" / "thermodynamics.json"

COLUMNS = ["Step", "Temp", "PotEng", "KinEng", "TotEng", "Press", "Volume"]


def rows_for(steps, temp0):
    """Thermo rows with every column a known function of the step."""
    return [[s, temp0 + 0.5 * k, -100.0 - k, 2.0 + 0.25 * k, -98.0 - 0.75 * k, 1.0 + (k % 3), 1000.0]
            for k, s in enumerate(steps)]


def read_csv(path):
    with open(path) as f:
        reader = csv.DictReader(f)
        return [{k: float(v) if k != "quantity" else v for k, v in row.items()} for row in reader]


def run(tmp_path, runs, *extra):
    tmp_path.mkdir(parents=True, exist_ok=True)
    log = tmp_path / "log.lammps"
    write_log(log, runs)
    out = tmp_path / "out"
    run_script(SCRIPT, "--log", log, "--outdir", out, *extra)
    return out


def expected_stats(rows):
    """count, mean, sample std (ddof=1, as polars), min, max of each column, worked out directly."""
    a = np.array(rows, dtype=float)
    return {c: {"count": len(a), "mean": a[:, j].mean(), "std": a[:, j].std(ddof=1),
                "min": a[:, j].min(), "max": a[:, j].max()} for j, c in enumerate(COLUMNS)}


def test_single_segment_rows_and_last_block_statistics(tmp_path, checker):
    first = rows_for(range(0, 110, 10), 300.0)
    second = rows_for(range(120, 230, 10), 400.0)      # steps keep increasing: same segment
    out = run(tmp_path, [(COLUMNS, first), (COLUMNS, second)])

    rows = read_csv(out / "thermodynamics.csv")
    checker.chk("rows: both blocks concatenated", len(rows), len(first) + len(second))
    for i, want in enumerate(first + second):
        for j, c in enumerate(COLUMNS):
            checker.chk(f"row {i} {c}", rows[i][c], float(want[j]), tol=1e-9)

    stats = {r["quantity"]: r for r in read_csv(out / "statistics.csv")}
    for c, want in expected_stats(second).items():       # over the LAST block only
        for key, value in want.items():
            checker.chk(f"statistics {c} {key}", stats[c][key], float(value), tol=1e-9)

    for stem in ("temperature", "total_energy"):
        for ext in ("pdf", "png"):
            checker.chk(f"{stem}.{ext} written", (out / f"{stem}.{ext}").is_file(), True)


def test_reset_timestep_starts_a_new_segment(tmp_path, checker):
    first = rows_for(range(0, 110, 10), 300.0)
    after_reset = rows_for(range(0, 60, 10), 350.0)    # step counter went back to 0
    out = run(tmp_path, [(COLUMNS, first), (COLUMNS, after_reset)])

    for n, block in ((1, first), (2, after_reset)):
        rows = read_csv(out / f"thermodynamics_{n:02d}.csv")
        checker.chk(f"segment {n} rows", len(rows), len(block))
        stats = {r["quantity"]: r for r in read_csv(out / f"statistics_{n:02d}.csv")}
        for c, want in expected_stats(block).items():
            checker.chk(f"segment {n} {c} mean", stats[c]["mean"], float(want["mean"]), tol=1e-9)
    checker.chk("no unnumbered csv when split", (out / "thermodynamics.csv").exists(), False)


@pytest.mark.xfail(strict=True, reason="finding: a continued run (its first step repeats the previous run's last, "
                   "as LAMMPS prints it) is split as if the step counter had been reset; README, Findings")
def test_continued_run_stays_in_one_segment(tmp_path):
    first = rows_for(range(0, 110, 10), 300.0)
    continued = rows_for(range(100, 160, 10), 350.0)   # starts at 100, the step the first run ended on
    out = run(tmp_path, [(COLUMNS, first), (COLUMNS, continued)])
    assert (out / "thermodynamics.csv").is_file()


def test_statistics_ignore_earlier_blocks_and_timestep(tmp_path, checker):
    """Invariant: the statistics depend only on the segment's last block, and --timestep changes only the x axis."""
    last = rows_for(range(200, 310, 10), 410.0)
    a = run(tmp_path / "a", [(COLUMNS, rows_for(range(0, 110, 10), 300.0)), (COLUMNS, last)])
    b = run(tmp_path / "b", [(COLUMNS, rows_for(range(0, 50, 10), 999.0)), (COLUMNS, last)], "--timestep", "0.001")
    sa = (a / "statistics.csv").read_text()
    sb = (b / "statistics.csv").read_text()
    checker.chk("statistics identical", sa, sb)


@pytest.fixture(scope="module")
def fixture_output(tmp_path_factory):
    out = tmp_path_factory.mktemp("fixture")
    run_script(SCRIPT, "--log", FIXTURE, "--outdir", out)
    return out


def test_against_simledger_parser(fixture_output, checker):
    """Independent implementation: simledger's own parse of the same log, per run."""
    parse_log_stream = ledger_parser("lammps").parse_log_stream
    with open(FIXTURE) as f:
        runs = [s for s in parse_log_stream(f)["segments"] if s.get("thermo")]
    checker.chk("runs found by simledger", len(runs), 2)
    # thermodynamics.py splits these two runs into two segments (finding above), one run per csv
    for n, seg in enumerate(runs, start=1):
        rows = read_csv(fixture_output / f"thermodynamics_{n:02d}.csv")
        checker.chk(f"run {n} rows", len(rows), seg["thermo_rows"])
        half = rows[len(rows) // 2:]
        for col, st in seg["thermo"].items():
            checker.chk(f"run {n} {col} first", rows[0][col], st["first"], tol=0.0)
            checker.chk(f"run {n} {col} last", rows[-1][col], st["last"], tol=0.0)
            mean = math.fsum(r[col] for r in half) / len(half)
            checker.chk(f"run {n} {col} second-half mean", mean, st["mean"], tol=1e-9 * max(1.0, abs(st["mean"])))


def test_regression_baseline(fixture_output, checker):
    baseline = json.loads(BASELINE.read_text())
    for name, quantities in baseline.items():
        stats = {r["quantity"]: r for r in read_csv(fixture_output / name)}
        for quantity, want in quantities.items():
            for key, value in want.items():
                checker.chk(f"{name} {quantity} {key}", stats[quantity][key], value,
                            tol=1e-12 * max(1.0, abs(value)))
