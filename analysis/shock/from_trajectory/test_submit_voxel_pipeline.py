"""Verification of submit_voxel_pipeline.sh (see README.md next to it, ## Verification).

The script is run for real, with a stub sbatch on PATH that records each call (its arguments and
the TRAJ_DIR it would hand the job) and prints a job id.
"""

import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUBMIT = HERE / "submit_voxel_pipeline.sh"

STUB_SBATCH = """#!/bin/bash
n=$(( $(wc -l < "$SBATCH_LOG" 2>/dev/null || echo 0) + 1 ))
echo "CALL $* || TRAJ_DIR=${TRAJ_DIR:-}" >> "$SBATCH_LOG"
echo "9$n"
"""

CONF = """TRAJECTORY="{traj}"
Y_CENTER=30
Z_CENTER=30
JET_COMPRESSED_DENSITY_THRESHOLD={threshold}
CRATER_INITIAL_CUTOFF=5.0
CRATER_SECONDARY_CUTOFF=3.0
SPHERE_Y_CENTER="$Y_CENTER"
SPHERE_Z_CENTER="$Z_CENTER"
VENV_PATH="$REPO_ROOT/analysis/.venv"
SLURM_ACCOUNT=acct
SLURM_PARTITION=part
WORKERS=4
VOXEL_MEM=8G
VOXEL_TIME=00:10:00
ARRAY_LIMIT=16
MERGE_MEM=8G
MERGE_TIME=00:10:00
INDEX_TIME=01:00:00
"""


def _submit(tmp_path, threshold="1.3", index=None, done=(), final=False):
    run = tmp_path / "run"
    traj_dir = tmp_path / "md"
    stub = tmp_path / "bin"
    for d in (run, traj_dir, stub, run / "voxel_output"):
        d.mkdir(exist_ok=True)
    traj = traj_dir / "traj.lammpstrj"
    traj.write_text("x")
    (stub / "sbatch").write_text(STUB_SBATCH)
    (stub / "sbatch").chmod(0o755)
    (run / "submit_voxel_pipeline.conf").write_text(CONF.format(traj=traj, threshold=threshold))
    if index is not None:
        idx = run / "traj.lammpstrj.frames"
        idx.write_text("".join(f"{s} {100 * k} 100\n" for k, s in enumerate(index)))
        os.utime(traj, (1, 1))                       # the index is newer than the trajectory
    for step in done:
        (run / "voxel_output" / f"output_{step}.h5").write_text("")
    if final:
        (run / "trajectory.h5").write_text("")
    log = tmp_path / "sbatch.log"
    env = dict(os.environ, PATH=f"{stub}:{os.environ['PATH']}", SBATCH_LOG=str(log))
    env.pop("TRAJ_DIR", None)
    proc = subprocess.run(["bash", str(SUBMIT)], cwd=run, env=env, capture_output=True, text=True)
    calls = log.read_text().splitlines() if log.exists() else []
    return proc, calls, run, traj_dir


def test_submit_refuses_a_missing_conf_and_placeholder_values(tmp_path):
    proc = subprocess.run(["bash", str(SUBMIT)], cwd=tmp_path, capture_output=True, text=True)
    assert proc.returncode == 1 and "no config" in proc.stderr
    for threshold in ('""', "0"):
        proc, calls, _, _ = _submit(tmp_path, threshold=threshold)
        assert proc.returncode == 1 and "JET_COMPRESSED_DENSITY_THRESHOLD" in proc.stderr
        assert calls == []


def test_submit_indexes_first_when_the_index_is_missing(tmp_path):
    proc, calls, _, _ = _submit(tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1
    assert "--wrap=" in calls[0] and "voxel_analysis.py' --index" in calls[0]
    assert "submit_voxel_pipeline.sh' --config" in calls[0]


def test_submit_runs_pending_frames_then_the_merge_with_the_trajectory_dir(tmp_path):
    proc, calls, run, traj_dir = _submit(tmp_path, index=[0, 100, 200], done=[100])
    assert proc.returncode == 0, proc.stderr
    assert (run / "pending_frames.txt").read_text() == "0 0\n2 200\n"
    assert len(calls) == 2
    assert "--array=0-1%16" in calls[0] and "--cpus-per-task=4" in calls[0]
    assert "voxel_analysis.slurm" in calls[0]
    assert "--dependency=afterok:91" in calls[1] and "merge_h5.slurm" in calls[1]
    assert calls[1].endswith(f"TRAJ_DIR={traj_dir}")


def test_merge_only_path_also_gives_the_ledger_the_trajectory_dir(tmp_path):
    """The bug this rework fixed: the merge-only path submitted the merge without the
    directory the ledger hook records."""
    proc, calls, _, traj_dir = _submit(tmp_path, index=[0, 100], done=[0, 100])
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1 and "merge_h5.slurm" in calls[0] and "--dependency" not in calls[0]
    assert calls[0].endswith(f"TRAJ_DIR={traj_dir}")
    proc, calls, _, _ = _submit(tmp_path, index=[0, 100], done=[0, 100], final=True)
    assert "Nothing to do" in proc.stdout and len(calls) == 1      # no new call
