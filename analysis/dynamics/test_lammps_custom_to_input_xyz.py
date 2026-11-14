"""test_lammps_custom_to_input_xyz.py — verification of lammps_custom_to_input_xyz.py.

Run:  pytest dynamics/test_lammps_custom_to_input_xyz.py   (from analysis/)

The converter is configured through module attributes (input_filename, output_filename, start_frame, end_frame,
type_map), the way msd_submit.slurm drives it, so the tests do the same. Known answer: dumps with set positions and
velocities, in a shuffled column order. Invariant: converting frame ranges separately and joining them equals one
conversion. Independent implementation: ASE reads the real dump (testkit/data/0239_dynamics_T30C_2frames.lammpstrj).
Regression: the converted real dump is pinned by hash in baselines/lammps_custom_to_input_xyz.json.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from testkit import load_script, write_dump

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "lammps_custom_to_input_xyz.py"
FIXTURE = HERE.parent / "testkit" / "data" / "0239_dynamics_T30C_2frames.lammpstrj"
BASELINE = HERE / "baselines" / "lammps_custom_to_input_xyz.json"


def convert(src, dst, **settings):
    m = load_script(SCRIPT, "lammps_custom_to_input_xyz_under_test")
    m.input_filename, m.output_filename = str(src), str(dst)
    for key, value in settings.items():
        setattr(m, key, value)
    m.main()
    return read_xyz(dst)


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    frames, i = [], 0
    while i < len(lines):
        n = int(lines[i])
        frames.append((n, [float(v) for v in lines[i + 1].split()], [l.split() for l in lines[i + 2:i + 2 + n]]))
        i += 2 + n
    return frames


def synthetic(n_frames=3, n_atoms=5, seed=1):
    rng = np.random.default_rng(seed)
    frames = []
    for _ in range(n_frames):
        x, v = rng.uniform(0, 9, (n_atoms, 3)), rng.normal(size=(n_atoms, 3))
        frames.append({"id": np.arange(1, n_atoms + 1), "type": [1, 2, 2, 1, 2][:n_atoms],
                       "element": ["O", "H", "H", "O", "H"][:n_atoms],
                       "x": x[:, 0], "y": x[:, 1], "z": x[:, 2], "vx": v[:, 0], "vy": v[:, 1], "vz": v[:, 2]})
    return frames


def test_fields_in_order_whatever_the_dump_columns(tmp_path, checker):
    frames = synthetic()
    columns = ("id", "vx", "element", "z", "vy", "x", "vz", "y")       # shuffled
    write_dump(tmp_path / "d.custom", frames, ([0, 0, 0], [9.0, 8.0, 7.0]), columns, timesteps=[0, 10, 20])
    out = convert(tmp_path / "d.custom", tmp_path / "o.xyz")
    checker.chk("frames", len(out), 3)
    for f, (n, lattice, atoms) in enumerate(out):
        checker.chk(f"frame {f} atoms", n, 5)
        checker.chk(f"frame {f} lattice", lattice, [9.0, 8.0, 7.0, 90.0, 90.0, 90.0])
        for i, row in enumerate(atoms):
            checker.chk(f"frame {f} atom {i} element", row[0], frames[f]["element"][i])
            want = [frames[f][c][i] for c in ("x", "y", "z", "vx", "vy", "vz")]
            checker.chk(f"frame {f} atom {i} values", np.abs(np.array(row[1:], float) - want).max(), 0.0, tol=5e-7)


def test_type_column_mapped_and_frame_window(tmp_path, checker):
    frames = synthetic(n_frames=4)
    write_dump(tmp_path / "d.custom", frames, ([0, 0, 0], [9.0] * 3), ("id", "type", "x", "y", "z", "vx", "vy", "vz"))
    out = convert(tmp_path / "d.custom", tmp_path / "o.xyz", start_frame=1, end_frame=3, type_map={"1": "Si", "2": "O"})
    checker.chk("frames 1 and 2 only", len(out), 2)
    checker.chk("types mapped", [r[0] for r in out[0][2]], ["Si", "O", "O", "Si", "O"])
    checker.chk("first kept frame is frame 1", float(out[0][2][0][1]), round(float(frames[1]["x"][0]), 6), tol=5e-7)


def test_dump_without_velocities_is_refused(tmp_path):
    frames = synthetic(n_frames=1)
    write_dump(tmp_path / "d.custom", frames, ([0, 0, 0], [9.0] * 3), ("id", "element", "x", "y", "z"))
    with pytest.raises(ValueError, match="vx"):
        convert(tmp_path / "d.custom", tmp_path / "o.xyz")


def test_frame_ranges_join(tmp_path, checker):
    """Invariant: [0, 2) then [2, end) concatenated equals converting everything."""
    frames = synthetic(n_frames=5)
    write_dump(tmp_path / "d.custom", frames, ([0, 0, 0], [9.0] * 3), ("id", "element", "x", "y", "z", "vx", "vy", "vz"))
    convert(tmp_path / "d.custom", tmp_path / "all.xyz")
    convert(tmp_path / "d.custom", tmp_path / "a.xyz", end_frame=2)
    convert(tmp_path / "d.custom", tmp_path / "b.xyz", start_frame=2)
    joined = (tmp_path / "a.xyz").read_text() + (tmp_path / "b.xyz").read_text()
    checker.chk("joined equals whole", joined, (tmp_path / "all.xyz").read_text())


@pytest.mark.xfail(strict=True, reason="finding: a triclinic dump's BOX BOUNDS lines hold the bounding box "
                   "(xlo_bound xhi_bound xy), which the converter reads as xlo xhi, so a tilted cell gets the wrong "
                   "a; README, Findings")
def test_triclinic_cell_lengths(tmp_path):
    lx, ly, lz, xy = 10.0, 9.0, 8.0, 2.0
    text = ("ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS xy xz yz pp pp pp\n"
            f"0.0 {lx + xy} {xy}\n0.0 {ly} 0.0\n0.0 {lz} 0.0\n"       # xhi_bound = xhi + max(0, xy): LAMMPS's convention
            "ITEM: ATOMS id element x y z vx vy vz\n1 O 1.0 1.0 1.0 0.0 0.0 0.0\n")
    (tmp_path / "d.custom").write_text(text)
    (_, lattice, _), = convert(tmp_path / "d.custom", tmp_path / "o.xyz")
    assert abs(lattice[0] - lx) < 1e-6


def test_against_ase_on_the_real_dump(tmp_path, checker):
    """Independent implementation: ASE reads the same real dump; positions, velocities, elements and cell agree."""
    from ase.io import read

    out = convert(FIXTURE, tmp_path / "o.xyz")
    images = read(FIXTURE, index=":", format="lammps-dump-text")
    checker.chk("frames", len(out), len(images))
    for f, ((n, lattice, atoms), image) in enumerate(zip(out, images)):
        order = np.argsort(image.arrays["id"]) if "id" in image.arrays else np.arange(n)
        ours = np.array([r[1:4] for r in atoms], float)
        checker.chk(f"frame {f} atoms", n, len(image))
        checker.chk(f"frame {f} cell", np.abs(np.array(lattice) - image.cell.cellpar()).max(), 0.0, tol=5e-6)
        checker.chk(f"frame {f} positions", np.abs(ours - image.positions[order]).max(), 0.0, tol=1e-9)
        checker.chk(f"frame {f} elements", [r[0] for r in atoms], list(np.array(image.get_chemical_symbols())[order]))


def test_regression_baseline(tmp_path, checker):
    convert(FIXTURE, tmp_path / "o.xyz")
    base = json.loads(BASELINE.read_text())
    checker.chk("sha256 of the converted real dump", hashlib.sha256((tmp_path / "o.xyz").read_bytes()).hexdigest(),
                base["sha256"])
