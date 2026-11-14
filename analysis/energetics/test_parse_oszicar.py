"""test_parse_oszicar.py — verification of parse_oszicar.py.

Run:  pytest energetics/test_parse_oszicar.py   (from analysis/)

Known answer: OSZICARs written by testkit's write_oszicar with every ionic value set in the test. Independent
implementation: simledger's VASP parsers on the real MD OSZICAR (testkit/data/0295_OSZICAR). Regression: that file's
step count, first and last steps and means are pinned in baselines/parse_oszicar.json.
"""

import csv
import json
import math
from pathlib import Path

import pytest

from testkit import ledger_parser, load_script, run_script
from testkit.vasp_io import write_oszicar

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "parse_oszicar.py"
FIXTURE = HERE.parent / "testkit" / "data" / "0295_OSZICAR"
BASELINE = HERE / "baselines" / "parse_oszicar.json"

FIELDS = ("T", "E", "F", "E0", "EK", "SP", "SK")


def steps(n):
    return [{"N": k, "T": 290.0 + 3 * k, "E": -2384.1543 + 0.01 * k, "F": -2399.4930 + 0.02 * k,
             "E0": -2399.0516 + 0.015 * k, "EK": 15.339 + 0.1 * k, "SP": 0.0021 * k, "SK": 0.000055 * k}
            for k in range(1, n + 1)]


@pytest.fixture(scope="module")
def module():
    return load_script(SCRIPT, "parse_oszicar_under_test")


def test_every_ionic_step_read(tmp_path, module, checker):
    want = steps(12)
    write_oszicar(tmp_path / "OSZICAR", want)
    got = module.parse_oszicar(tmp_path / "OSZICAR")
    checker.chk("steps", len(got), len(want))
    for g, w in zip(got, want):
        checker.chk(f"step {w['N']} timestep", g["timestep"], w["N"])
        for key in FIELDS:
            # written with 8 significant figures (E, F, E0), 6 (EK) or 3 (SP, SK), T to the kelvin
            checker.chk(f"step {w['N']} {key}", g[key], w[key], tol=max(1e-6, 1e-5 * abs(w[key])))


def test_cli_csv_matches_the_function(tmp_path, module, checker):
    write_oszicar(tmp_path / "OSZICAR", steps(5))
    run_script(SCRIPT, tmp_path / "OSZICAR", "--csv")
    with open(tmp_path / "oszicar_data.csv") as f:
        rows = list(csv.DictReader(f))
    for row, g in zip(rows, module.parse_oszicar(tmp_path / "OSZICAR")):
        for key, value in g.items():
            checker.chk(f"csv {g['timestep']} {key}", float(row[key]), float(value), tol=0.0)
    checker.chk("csv rows", len(rows), 5)


def test_relaxation_without_temperatures_is_refused(tmp_path):
    (tmp_path / "OSZICAR").write_text(
        "       N       E                     dE             d eps       ncg     rms          rms(c)\n"
        "DAV:   1     0.136290603530E+04    0.13629E+04   -0.63247E+04   256   0.123E+03\n"
        "   1 F= -.23994930E+04 E0= -.23990516E+04  d E =-.239949E+04\n")
    with pytest.raises(AssertionError, match="No timestep data found"):
        run_script(SCRIPT, tmp_path / "OSZICAR")


def test_electronic_lines_do_not_matter(tmp_path, module, checker):
    """Invariant: how many electronic (DAV) iterations precede each ionic line does not change the result."""
    want = steps(6)
    write_oszicar(tmp_path / "few", want, electronic_lines=1)
    write_oszicar(tmp_path / "many", want, electronic_lines=40)
    checker.chk("same parse", module.parse_oszicar(tmp_path / "few"), module.parse_oszicar(tmp_path / "many"))


def test_against_simledger_parsers(module, checker):
    """Independent implementation: simledger's VASP parsers on the same real OSZICAR."""
    vasp = ledger_parser("vasp")
    text = FIXTURE.read_text()
    got = module.parse_oszicar(FIXTURE)
    last = vasp.parse_oszicar(text)
    checker.chk("ionic steps", got[-1]["timestep"], last["ionic_steps"])
    for key in ("F", "E0", "T"):
        checker.chk(f"last {key}", got[-1][key], last[key], tol=0.0)
    md = vasp.oszicar_md(text.splitlines())
    checker.chk("MD steps", len(got), md["md_steps"])
    half = got[len(got) // 2:]
    checker.chk("second-half mean T", math.fsum(s["T"] for s in half) / len(half), md["T_mean"], tol=1e-9)


def test_regression_baseline(module, checker):
    got = module.parse_oszicar(FIXTURE)
    base = json.loads(BASELINE.read_text())
    checker.chk("steps", len(got), base["steps"])
    for which, index in (("first", 0), ("last", -1)):
        for key, value in base[which].items():
            checker.chk(f"{which} {key}", got[index][key], value, tol=0.0)
    for key, value in base["mean"].items():
        checker.chk(f"mean {key}", math.fsum(s[key] for s in got) / len(got), value, tol=1e-12 * abs(value))
