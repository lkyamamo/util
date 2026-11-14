"""test_aggregate_diffusion.py — verification of aggregate_diffusion_vs_temperature.py.

Run:  pytest dynamics/test_aggregate_diffusion.py   (from analysis/)

Known answer: per-temperature analysis directories with dated diffusion CSVs set in the test. Invariant: the order
of the --entry arguments does not change the output. Regression: the real 0239 sweep's six msd.py results
(testkit/data/sweep_0239/) aggregate to the very CSV the pipeline wrote for that sweep, byte for byte. It is pure
parsing with no second implementation, so there is no independent-implementation check.
"""

from pathlib import Path

import pytest

from testkit import run_script

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "aggregate_diffusion_vs_temperature.py"
SWEEP = HERE.parent / "testkit" / "data" / "sweep_0239"
TEMPS = ((15, 288.15), (30, 303.15), (45, 318.15), (60, 333.15), (75, 348.15), (90, 363.15))


def write_dir(path, files):
    path.mkdir(parents=True, exist_ok=True)
    for name, text in files.items():
        (path / name).write_text(text)
    return path


def aggregate(tmp_path, entries):
    out = tmp_path / "out.csv"
    run_script(SCRIPT, *[a for e in entries for a in ("--entry", e)], "--output", out)
    return out.read_text().splitlines()


def test_newest_file_union_of_labels_sorted(tmp_path, checker):
    a = write_dir(tmp_path / "a", {"20260101_diffusion.csv": "label,D_1e-5_cm2_s\nO,9.0\n",          # older: ignored
                                   "20260301_diffusion.csv": "label,D_1e-5_cm2_s\ntotal,2.0\nO,1.5\nH,2.5\n"})
    b = write_dir(tmp_path / "b", {"20260301_diffusion.csv": "label,D_1e-5_cm2_s\nO,3.0\ntotal,3.5\n"})   # no H
    lines = aggregate(tmp_path, [f"60:333.15:{b}", f"30:303.15:{a}"])
    checker.chk("header: elements alphabetical, total last", lines[0], "temperature_C,temperature_K,D_H,D_O,D_total")
    checker.chk("30 C row from the newest file", lines[1], "30.0,303.15,2.5,1.5,2.0")
    checker.chk("60 C row: missing H is blank, not 0", lines[2], "60.0,333.15,,3.0,3.5")


def test_bad_entries_are_refused(tmp_path):
    empty = write_dir(tmp_path / "empty", {})
    with pytest.raises(AssertionError, match=r"no \[0-9\]\*_diffusion\.csv in"):
        aggregate(tmp_path, [f"30:303.15:{empty}"])
    with pytest.raises(AssertionError, match="Malformed --entry"):
        aggregate(tmp_path, ["30:303.15"])


def test_entry_order_does_not_matter(tmp_path, checker):
    entries = [f"{c}:{k}:{SWEEP / 'analysis' / f'0239_T{c}C_msd'}" for c, k in TEMPS]
    checker.chk("same output", aggregate(tmp_path, entries), aggregate(tmp_path, entries[::-1]))


def test_reproduces_the_real_sweep_csv(tmp_path, checker):
    entries = [f"{c}:{k}:{SWEEP / 'analysis' / f'0239_T{c}C_msd'}" for c, k in TEMPS]
    out = aggregate(tmp_path, entries)
    want = (SWEEP / "runs" / "0239" / "diffusion_vs_temperature.csv").read_text().splitlines()
    checker.chk("identical to the pipeline's CSV", out, want)
