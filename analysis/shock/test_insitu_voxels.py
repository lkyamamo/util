"""Verification of insitu_voxels.py (see README.md, ## Verification), without LAMMPS.

A stand-in for the LAMMPS library holds the committed silica-water slice in C arrays laid out as
LAMMPS lays out its own, split over pretend MPI ranks that run as threads. The result must match
from_trajectory/voxel_analysis.py on the same slice. The comparison inside a real run is done on CARC.
"""

import ctypes
import queue
import subprocess
import sys
import threading
from pathlib import Path

import h5py
import numpy as np
import pytest

from testkit import load_script, run_script

HERE = Path(__file__).resolve().parent
SLICE = HERE.parent / "testkit" / "data" / "shock_SiOH0_interface_slice.lammpstrj"
CENTER = 21.0
STEP = 5_000_000_000          # timesteps and atom counts are 64-bit in LAMMPS
iv = load_script(HERE / "insitu_voxels.py", "insitu_voxels_under_test")


class FakeLibrary:
    """lammps_extract_global / lammps_extract_atom over one rank's atoms (id type x y z vx .. fz)."""

    def __init__(self, atoms, box, natoms, triclinic=0):
        n = len(atoms)
        self.globals = {
            "nlocal": (ctypes.c_int * 1)(n), "natoms": (ctypes.c_int64 * 1)(natoms),
            "ntimestep": (ctypes.c_int64 * 1)(STEP), "triclinic": (ctypes.c_int * 1)(triclinic),
            "periodicity": (ctypes.c_int * 3)(1, 1, 1),
            "boxlo": (ctypes.c_double * 3)(*box[0]), "boxhi": (ctypes.c_double * 3)(*box[1])}
        # room for ghost atoms after the rank's own: they must not be read
        self.types = np.append(atoms[:, 1], [99, 99]).astype(np.intc)
        self.data, self.rows = {}, {}
        for name, first in (("x", 2), ("v", 5), ("f", 8)):
            a = np.ascontiguousarray(np.vstack([atoms[:, first:first + 3], np.full((2, 3), np.nan)]))
            self.data[name] = a
            self.rows[name] = (ctypes.c_void_p * (n + 2))(*(a.ctypes.data + 24 * i for i in range(n + 2)))

        def extract_global(ptr, name):
            return ctypes.addressof(self.globals[name.decode()]) if name.decode() in self.globals else None

        def extract_atom(ptr, name):
            name = name.decode()
            return self.types.ctypes.data if name == "type" else ctypes.addressof(self.rows[name])
        self.lammps_extract_global, self.lammps_extract_atom = extract_global, extract_atom


class FakeComm:
    def __init__(self, rank, size, boxes):
        self.rank, self.size, self.boxes, self.aborted = rank, size, boxes, None

    def send(self, obj, dest):
        self.boxes[self.rank, dest].put(obj)

    def recv(self, source):
        return self.boxes[source, self.rank].get(timeout=30)

    def Abort(self, code):
        self.aborted = code


def slice_atoms():
    lines = SLICE.read_text().splitlines()
    box = np.array([line.split() for line in lines[5:8]], dtype=float).T
    return np.array([line.split() for line in lines[9:]], dtype=float), box


def run_ranks(out, pieces, box, natoms, **kw):
    size = len(pieces)
    boxes = {(a, b): queue.Queue() for a in range(size) for b in range(size)}
    comms = [FakeComm(r, size, boxes) for r in range(size)]

    def rank(comm, atoms):
        lmp = iv.Lammps(FakeLibrary(atoms, box, natoms, **kw), None)
        iv.run_or_abort(comm, lambda: iv.save_frame(lmp, comm, CENTER, CENTER, out))
    threads = [threading.Thread(target=rank, args=a) for a in zip(comms, pieces)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    return [c.aborted for c in comms]


def datasets(path):
    with h5py.File(path, "r") as f:
        return {k: f[k][()] for k in f}, dict(f.attrs)


@pytest.mark.parametrize("ranks", [1, 2, 8])
def test_ranks_together_match_the_dump_reader(tmp_path, ranks):
    """Atoms shuffled over the ranks, one rank empty, and some atoms just past a periodic edge, as
    LAMMPS leaves them between neighbour-list builds."""
    atoms, box = slice_atoms()
    run_script(HERE / "from_trajectory" / "voxel_analysis.py", SLICE, tmp_path / "dump.h5",
               "--y-center", CENTER, "--z-center", CENTER)
    expected, expected_attrs = datasets(tmp_path / "dump.h5")

    moved = atoms[np.random.default_rng(1).permutation(len(atoms))]
    for d in range(3):
        x, length = moved[:, 2 + d], box[1, d] - box[0, d]
        low, high = x < box[0, d] + 0.2, x > box[1, d] - 0.2
        assert low.any() and high.any()
        x[low] += length
        x[high] -= length
    pieces = np.array_split(moved, max(1, ranks - 1)) + ([moved[:0]] if ranks > 1 else [])
    assert run_ranks(tmp_path / "out", pieces, box, len(atoms)) == [None] * ranks

    got, attrs = datasets(tmp_path / "out" / f"output_{STEP}.h5")
    assert sorted(got) == sorted(expected) and "virial_pressure" in got
    for k in expected:
        # the virial nearly cancels in some voxels, so its error is relative to the largest value
        atol = 1e-5 * np.nanmax(np.abs(expected[k])) if "pressure" in k else 0
        np.testing.assert_allclose(got[k], expected[k], rtol=1e-5, atol=atol, err_msg=k)
    assert attrs.pop("timestep") == STEP and expected_attrs.pop("timestep") == 0
    assert attrs == expected_attrs


def test_errors_abort_the_run_and_leave_no_file(tmp_path, capfd):
    atoms, box = slice_atoms()
    assert run_ranks(tmp_path / "a", [atoms], box, len(atoms) + 1) == [1]          # an atom is missing
    assert "LAMMPS has" in capfd.readouterr().err
    assert run_ranks(tmp_path / "b", [atoms], box, len(atoms), triclinic=1) == [1]
    assert "orthogonal" in capfd.readouterr().err
    assert not list(tmp_path.rglob("output_*"))


def test_a_write_that_fails_leaves_the_final_name_alone(tmp_path, monkeypatch):
    """The disk fills up half way through: the run aborts, and the earlier complete file survives."""
    atoms, box = slice_atoms()
    final = tmp_path / f"output_{STEP}.h5"
    final.write_text("complete")
    create = h5py.Group.create_dataset

    def full_disk(self, name, *args, **kw):
        if name == "si_surface":
            raise OSError("No space left on device")
        return create(self, name, *args, **kw)
    monkeypatch.setattr(h5py.Group, "create_dataset", full_disk)
    assert run_ranks(tmp_path, [atoms], box, len(atoms)) == [1]
    assert final.read_text() == "complete"


# ----------------------------------------------------------------------------- slow

RANK_0 = """
import resource, sys, time
import numpy as np
sys.path.insert(0, sys.argv[1])
import insitu_voxels as iv
from voxel_frame import write_frame_h5
shape, per_rank = (250, 200, 200), 1000
hi = [10.0 * n for n in shape]
spec = iv.frame_spec([0.0] * 3, hi, [False, True, True], 1000.0, 1000.0, True)
part = np.ones((len(iv.sum_names(spec)), per_rank)) * 100
rod = {k: [] for k in iv.ROD_ATOMS}
def parts():
    for first in range(0, 10_000_000, per_rank):
        yield np.arange(first, first + per_rank), part.copy(), np.arange(4), np.full(4, 50.0), rod
t = time.time()
sums, si_top, keep = iv.add_parts(parts(), spec)
t1 = time.time()
write_frame_h5(sys.argv[2], 0, 10**9, spec, sums, si_top, keep)
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
assert sums["count"].sum() == 10**9
print(f"{t1 - t:.1f} {time.time() - t1:.1f} {peak / 2**30:.2f}")
"""


@pytest.mark.slow
def test_rank_0_on_the_grid_of_a_billion_atoms(tmp_path):
    """10⁷ voxels from 10⁴ ranks: adding them up, writing the h5, and rank 0's peak memory."""
    proc = subprocess.run([sys.executable, "-c", RANK_0, str(HERE), str(tmp_path / "o.h5")],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    add, write, peak = map(float, proc.stdout.split())
    print(f"adding {add} s, writing {write} s, peak {peak} GB, "
          f"file {(tmp_path / 'o.h5').stat().st_size / 2**20:.0f} MB")
    assert peak < 6 and add + write < 60
