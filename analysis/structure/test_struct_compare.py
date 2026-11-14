"""test_struct_compare.py — verification of struct_compare.py.

Run:  pytest structure/test_struct_compare.py   (from analysis/)

Known answer: structure pairs built in the test, with set per-atom displacements (one across the periodic boundary)
or a set strain. Invariants: a structure compared with itself, and the pair swapped. Independent implementation:
ASE reads the same files (volume, cell) and computes the minimum-image displacements itself. Regression: the real
CG pair of run 0271 (testkit/data/0271_start.data, 0271_final.data), pinned in baselines/struct_compare.json.
"""

import json
import re
from pathlib import Path

import numpy as np
import pytest

from testkit import load_script, run_script, write_data

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "struct_compare.py"
DATA = HERE.parent / "testkit" / "data"
ORIG, CG = DATA / "0271_start.data", DATA / "0271_final.data"
BASELINE = HERE / "baselines" / "struct_compare.json"
MASSES = {1: 28.0855, 2: 15.9994}


@pytest.fixture(scope="module")
def module():
    return load_script(SCRIPT, "struct_compare_under_test")


def report(orig, cg):
    """Run the script and pull its printed numbers out of the report."""
    text = run_script(SCRIPT, orig, cg, "--no-export").stdout
    num = r"([-+]?\d+\.\d+)"
    out = {
        "V_orig": float(re.search(r"Original : " + num, text).group(1)),
        "V_cg": float(re.search(r"CG       : " + num, text).group(1)),
        "dV_over_V": float(re.search(r"ΔV/V     : " + num, text).group(1)),
        "msd": float(re.search(r"MSD \(Å²\)\s+: " + num, text).group(1)),
        "mean_disp": float(re.search(r"Mean displacement \(Å\) : " + num, text).group(1)),
        "lattice": {m.group(1): (float(m.group(2)), float(m.group(3)))
                    for m in re.finditer(r"^\s+([abcαβγ]) \S+\s+" + num + r"\s+" + num, text, re.M)},
        "species": {m.group(1): (float(m.group(2)), int(m.group(3)))
                    for m in re.finditer(r"^\s+(Si|O)\s+" + num + r"\s+\S+\s+(\d+)$", text, re.M)},
    }
    return out


def pair(tmp_path, types, positions, cg_positions, box=10.0, cg_box=None):
    tmp_path.mkdir(parents=True, exist_ok=True)
    cg_box = [box] * 3 if cg_box is None else cg_box
    write_data(tmp_path / "orig.data", positions, types, MASSES, ([0, 0, 0], [box] * 3))
    write_data(tmp_path / "cg.data", cg_positions, types, MASSES, ([0, 0, 0], cg_box))
    return tmp_path / "orig.data", tmp_path / "cg.data"


def lattice_points():
    rng = np.random.default_rng(7)
    return rng.uniform(1.0, 9.0, size=(12, 3)), np.array([1, 2] * 6)


def test_set_displacements_with_one_across_the_boundary(tmp_path, module, checker):
    pos, types = lattice_points()
    pos[0] = [9.8, 5.0, 5.0]
    d = np.zeros_like(pos)
    d[0] = [0.5, 0.0, 0.0]                 # 9.8 -> 10.3, written wrapped as 0.3: the minimum image is +0.5
    d[1] = [0.0, -0.3, 0.4]
    d[2] = [0.1, 0.1, 0.1]
    cg = pos + d
    cg[0, 0] -= 10.0
    o, c = pair(tmp_path, types, pos, cg)

    disp, com = module.compute_displacements(pos, cg, np.eye(3) * 10.0, np.array([MASSES[t] for t in types]))
    checker.chk("per-atom |d| (function)", np.abs(disp - np.linalg.norm(d, axis=1)).max(), 0.0, tol=1e-12)
    w = np.array([MASSES[t] for t in types])
    checker.chk("COM shift (function)", np.abs(com - (w[:, None] * d).sum(0) / w.sum()).max(), 0.0, tol=1e-12)

    r = report(o, c)
    msd = (np.linalg.norm(d, axis=1) ** 2).mean()
    checker.chk("MSD (report)", r["msd"], msd, tol=5e-7)
    checker.chk("mean displacement (report)", r["mean_disp"], np.linalg.norm(d, axis=1).mean(), tol=5e-7)
    checker.chk("ΔV/V (report)", r["dV_over_V"], 0.0, tol=5e-5)
    for sp, t in (("Si", 1), ("O", 2)):
        sel = types == t
        checker.chk(f"{sp} MSD (report)", r["species"][sp][0], (np.linalg.norm(d[sel], axis=1) ** 2).mean(), tol=5e-7)
        checker.chk(f"{sp} count (report)", r["species"][sp][1], int(sel.sum()))


def test_set_strain(tmp_path, checker):
    pos, types = lattice_points()
    s = 0.02
    o, c = pair(tmp_path, types, pos, pos * [1 + s, 1, 1], cg_box=[10.0 * (1 + s), 10.0, 10.0])
    r = report(o, c)
    checker.chk("ΔV/V", r["dV_over_V"], s, tol=5e-5)
    checker.chk("V_cg", r["V_cg"], 1000.0 * (1 + s), tol=5e-5)
    checker.chk("a", r["lattice"]["a"][1], 10.0 * (1 + s), tol=5e-6)
    checker.chk("b unchanged", r["lattice"]["b"][1], 10.0, tol=5e-6)
    checker.chk("MSD = s² <x²>", r["msd"], (s * pos[:, 0]) @ (s * pos[:, 0]) / len(pos), tol=5e-7)


def test_self_comparison_and_swap(tmp_path, checker):
    pos, types = lattice_points()
    o, _ = pair(tmp_path / "self", types, pos, pos)
    r = report(o, o)
    checker.chk("self MSD", r["msd"], 0.0, tol=0.0)
    checker.chk("self ΔV/V", r["dV_over_V"], 0.0, tol=0.0)
    o, c = pair(tmp_path / "swap", types, pos, pos * 1.01, cg_box=[10.1] * 3)
    forward, backward = report(o, c), report(c, o)
    checker.chk("swap flips the sign of ΔV/V", np.sign(forward["dV_over_V"]), -np.sign(backward["dV_over_V"]))
    checker.chk("(1 + x)(1 + y) = 1", (1 + forward["dV_over_V"]) * (1 + backward["dV_over_V"]), 1.0, tol=1e-4)


@pytest.mark.xfail(strict=True, reason="finding: species are looked up by atom position, not by type, so per-species "
                   "results are mislabelled when atom 1 is not type 1 (as in the real 0271 pair); README, Findings")
def test_species_follow_types_whatever_the_atom_order(tmp_path):
    pos, types = lattice_points()
    types = np.array([2, 2, 1] * 4)                   # 4 Si (type 1), 8 O (type 2); atom 1 is O
    o, c = pair(tmp_path, types, pos, pos + 0.1)
    assert report(o, c)["species"].get("Si", (None, 0))[1] == 4


def test_against_ase(module, checker):
    """Independent implementation: ASE's volume, cell and minimum-image displacements on the real pair."""
    from ase.geometry import find_mic
    from ase.io import read

    a = read(ORIG, format="lammps-data", atom_style="atomic", sort_by_id=True)
    b = read(CG, format="lammps-data", atom_style="atomic", sort_by_id=True)
    r = report(ORIG, CG)
    checker.chk("V original", r["V_orig"], a.get_volume(), tol=5e-5)
    checker.chk("V CG", r["V_cg"], b.get_volume(), tol=5e-5)
    for name, value in zip("abcαβγ", b.cell.cellpar()):
        checker.chk(f"CG {name}", r["lattice"][name][1], value, tol=5e-6)
    vec, _ = find_mic(b.positions - a.positions, a.cell, pbc=True)
    disp, _ = module.compute_displacements(a.positions, b.positions, np.array(a.cell), np.ones(len(a)))
    checker.chk("per-atom displacement vs ASE find_mic", np.abs(disp - np.linalg.norm(vec, axis=1)).max(), 0.0,
                tol=1e-10)
    checker.chk("MSD (report) vs ASE", r["msd"], (np.linalg.norm(vec, axis=1) ** 2).mean(), tol=5e-7)


def test_regression_baseline(checker):
    base = json.loads(BASELINE.read_text())
    r = report(ORIG, CG)
    for key in ("V_orig", "V_cg", "dV_over_V", "msd", "mean_disp"):
        checker.chk(key, r[key], base[key], tol=0.0)
    for sp, (msd, n) in base["species"].items():
        checker.chk(f"species {sp}", r["species"][sp], (msd, n))
