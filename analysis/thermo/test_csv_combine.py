"""test_csv_combine.py — verification of csv_combine.py.

Run:  pytest thermo/test_csv_combine.py   (from analysis/)

Known answer: numbered CSVs with set rows, combined in numeric (not lexical) order with one header. Invariant: the
order the files were created in does not matter. Regression: combining thermodynamics.py's two real per-run CSVs
(from testkit/data/0304_log.lammps) reproduces their rows exactly. No second implementation exists for a file
concatenation, so there is no independent-implementation check.
"""

import csv
from pathlib import Path

import pytest

from testkit import run_script

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "csv_combine.py"
THERMO = HERE / "thermodynamics.py"
FIXTURE = HERE.parent / "testkit" / "data" / "0304_log.lammps"

HEADER = ["Step", "Temp"]


def write(path, rows, header=HEADER):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        if header:
            w.writerow(header)
        w.writerows(rows)


def read(path):
    with open(path, newline="") as f:
        return list(csv.reader(f))


def test_numeric_order_one_header_empty_file_skipped(tmp_path, checker):
    parts = tmp_path / "parts"
    parts.mkdir()
    write(parts / "10.thermodynamics.csv", [["100", "3.0"]])
    write(parts / "2.thermodynamics.csv", [["20", "2.0"], ["30", "2.5"]])
    write(parts / "1.thermodynamics.csv", [["0", "1.0"]])
    (parts / "3.thermodynamics.csv").write_text("")              # empty: skipped
    (parts / "notes.csv").write_text("not,matched\n")             # other names are not picked up
    out = tmp_path / "combined.csv"
    run_script(SCRIPT, parts, out)

    checker.chk("combined rows", read(out), [HEADER, ["0", "1.0"], ["20", "2.0"], ["30", "2.5"], ["100", "3.0"]])


def test_creation_order_does_not_matter(tmp_path, checker):
    rows = {n: [[str(10 * n), f"{n}.5"]] for n in (5, 1, 12, 3)}
    outputs = []
    for label, order in (("a", [5, 1, 12, 3]), ("b", [3, 12, 1, 5])):
        parts = tmp_path / label
        parts.mkdir()
        for n in order:
            write(parts / f"{n}.thermodynamics.csv", rows[n])
        out = tmp_path / f"{label}.csv"
        run_script(SCRIPT, parts, out)
        outputs.append(out.read_text())
    checker.chk("same output", outputs[0], outputs[1])


def test_unnumbered_name_is_refused(tmp_path):
    parts = tmp_path / "parts"
    parts.mkdir()
    write(parts / "run.thermodynamics.csv", [["0", "1.0"]])
    with pytest.raises(AssertionError, match="does not match expected format"):
        run_script(SCRIPT, parts, tmp_path / "out.csv")


def test_real_per_run_csvs_round_trip(tmp_path, checker):
    """Regression on real output: thermodynamics.py's two per-run CSVs from the fixture log, combined."""
    thermo = tmp_path / "thermo"
    run_script(THERMO, "--log", FIXTURE, "--outdir", thermo)
    parts = tmp_path / "parts"
    parts.mkdir()
    first, second = read(thermo / "thermodynamics_01.csv"), read(thermo / "thermodynamics_02.csv")
    write(parts / "1.thermodynamics.csv", first[1:], header=first[0])
    write(parts / "2.thermodynamics.csv", second[1:], header=second[0])
    out = tmp_path / "combined.csv"
    run_script(SCRIPT, parts, out)

    combined = read(out)
    checker.chk("header", combined[0], first[0])
    checker.chk("row count", len(combined) - 1, (len(first) - 1) + (len(second) - 1))
    checker.chk("rows", combined[1:], first[1:] + second[1:])
