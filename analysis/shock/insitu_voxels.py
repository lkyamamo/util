"""Save each frame's voxels while LAMMPS runs, so that no trajectory has to be kept.

LAMMPS calls save_voxels on every MPI rank (``fix python/invoke``; input lines in README.md). Each
rank sums its own atoms into the voxels they are in and sends only those to rank 0, which holds the
full grid and writes OUTPUT_DIR/output_<step>.h5, the same file ``from_trajectory/voxel_analysis.py``
makes from a dump. Settings are environment variables: Y_CENTER and Z_CENTER (the bubble's axis, Å)
and OUTPUT_DIR (default: voxel_output).

Any error aborts the run: LAMMPS ignores errors in Python, which would lose frames silently.
"""

import ctypes
import os
import sys
import traceback
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from voxel_sums import (ROD_ATOMS, frame_spec, new_accumulators, sum_names,  # noqa: E402
                        touched_voxels)


class Lammps:
    """Read-only access to the running LAMMPS. Not the lammps Python package: its extract_box
    re-initializes the domain in the middle of the run."""

    def __init__(self, lib, ptr):
        self.ptr = ptr
        self._global, self._atom = lib.lammps_extract_global, lib.lammps_extract_atom
        for f in (self._global, self._atom):
            f.argtypes, f.restype = [ctypes.c_void_p, ctypes.c_char_p], ctypes.c_void_p

    def get(self, name, ctype, n=1):
        address = self._global(self.ptr, name.encode())
        if not address:
            raise RuntimeError(f"LAMMPS does not provide {name}")
        return list((ctype * n).from_address(address))

    def atoms(self):
        """This rank's atoms as columns, read in place (no copy)."""
        n = self.get("nlocal", ctypes.c_int)[0]
        if n == 0:
            return {k: np.empty(0) for k in ("type", "x", "y", "z", "vx", "vy", "vz", "fx", "fy", "fz")}
        types = (ctypes.c_int * n).from_address(self._atom(self.ptr, b"type"))
        c = {"type": np.frombuffer(types, dtype=np.intc)}
        for name, columns in (("x", "xyz"), ("v", ("vx", "vy", "vz")), ("f", ("fx", "fy", "fz"))):
            rows = ctypes.c_void_p.from_address(self._atom(self.ptr, name.encode())).value  # double **
            a = np.frombuffer((ctypes.c_double * (3 * n)).from_address(rows)).reshape(n, 3)
            c.update(zip(columns, a.T))
        return c


def rank_part(atoms, spec):
    """What one rank sends: its voxels and their sums, its Si columns and their tops, its rod atoms."""
    _, ny, nz = spec["shape"]
    si_top, keep = np.full(ny * nz, -np.inf), {k: [] for k in ROD_ATOMS}
    voxels, part = touched_voxels(atoms, spec, si_top, keep)
    columns = np.flatnonzero(np.isfinite(si_top))
    return voxels, part, columns, si_top[columns], keep


def add_parts(parts, spec):
    """Every rank's part, one at a time -> the full-grid accumulators."""
    sums, si_top, keep = new_accumulators(spec)
    for voxels, part, columns, tops, rod in parts:
        for name, values in zip(sum_names(spec), part):
            sums[name][voxels] += values
        si_top[columns] = np.maximum(si_top[columns], tops)
        for k in ROD_ATOMS:
            keep[k] += rod[k]
    return sums, si_top, {k: np.concatenate(v) if v else np.empty((0, 3)) for k, v in keep.items()}


def save_frame(lmp, comm, y_center, z_center, output_dir):
    if lmp.get("triclinic", ctypes.c_int)[0]:
        raise RuntimeError("the box must be orthogonal")
    spec = frame_spec(lmp.get("boxlo", ctypes.c_double, 3), lmp.get("boxhi", ctypes.c_double, 3),
                      [p == 1 for p in lmp.get("periodicity", ctypes.c_int, 3)],
                      y_center, z_center, has_forces=True)
    mine = rank_part(lmp.atoms(), spec)
    if comm.rank != 0:
        comm.send(mine, dest=0)
        return
    from voxel_frame import write_frame_h5  # scipy and h5py: only rank 0 loads them

    def parts():
        yield mine
        for rank in range(1, comm.size):
            yield comm.recv(source=rank)

    sums, si_top, keep = add_parts(parts(), spec)
    step, n_atoms = (lmp.get(k, ctypes.c_int64)[0] for k in ("ntimestep", "natoms"))
    counted = int(sums["count"].sum())
    if counted != n_atoms:
        raise RuntimeError(f"step {step}: the ranks hold {counted} atoms but LAMMPS has {n_atoms}")
    os.makedirs(output_dir, exist_ok=True)
    write_frame_h5(Path(output_dir) / f"output_{step}.h5", step, n_atoms, spec, sums, si_top, keep)


def run_or_abort(comm, work):
    try:
        work()
    except BaseException:
        traceback.print_exc()
        sys.stderr.flush()
        comm.Abort(1)


def save_voxels(handle):
    """Called by LAMMPS on every rank, with a handle to itself."""
    import mpi4py
    mpi4py.rc.initialize = mpi4py.rc.finalize = False  # LAMMPS has started MPI and will end it
    from mpi4py import MPI

    def work():
        pointer = ctypes.pythonapi.PyCapsule_GetPointer
        pointer.argtypes, pointer.restype = [ctypes.py_object, ctypes.c_char_p], ctypes.c_void_p
        save_frame(Lammps(ctypes.CDLL(None), pointer(handle, None)), MPI.COMM_WORLD,
                   float(os.environ["Y_CENTER"]), float(os.environ["Z_CENTER"]),
                   os.environ.get("OUTPUT_DIR", "voxel_output"))
    run_or_abort(MPI.COMM_WORLD, work)
