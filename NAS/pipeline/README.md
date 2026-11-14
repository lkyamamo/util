# NAS pipeline: HPC → NAS transfer

`nas.sh` pulls directories from endeavour (`REMOTE_BASE`, `/scratch1/lkyamamo`) down to the NAS drive
(`LOCAL_BASE`, `/Volumes/Elements`) with rsync. It runs on the Mac with the system bash 3.2, so it avoids bash 4
syntax.

```bash
./nas.sh sync [--force] [--skip-trajectory|--no-skip-trajectory] [--dry-run] [dirname]
./nas.sh status                    # where each directory stands
./nas.sh manifest [--force] <dirname>
./nas.sh relink [--dry-run]        # rewrite remote-namespace symlinks as local relative ones
```

| File | What it is |
|---|---|
| `nas.sh` | The transfer script. |
| `nas.config` | Its configuration: connection, the directories to transfer (`DIRECTORIES`), the files that go first and last (`RSYNC_PRIORITY_FIRST`, `RSYNC_PRIORITY_LAST`), `ALWAYS_EXCLUDE`, `SKIP_TRAJECTORY`. |
| `ARCHIVE_MODE_NOTES.md` | The removed HPC-side SLURM compression mode: how to get its code back from git, and the defects to fix before re-enabling it. |

## How a sync runs

- **Two global phases.** Phase 1, for every directory: the priority files, then everything except the deferred
  patterns. Phase 2, for every directory: the deferred patterns (trajectories). Every directory's small, important
  files land before any bulk trajectory starts moving. `--skip-trajectory` (or `SKIP_TRAJECTORY=true`) skips phase 2;
  those directories stop at `MAIN_DONE` rather than `UPLOADED`, and a later run without the flag finishes them.
- **Never transferred.** `ALWAYS_EXCLUDE` lists data that should never reach the NAS: the dielectric
  `dumps/dielectric.*.custom` trajectories (reduced to dipole lines on the HPC), `CHG`, copies of the LAMMPS and VASP
  executables in run directories, and the per-rank dipole warning logs.
- **Symlinks are relinked, not copied.** `rsync -a` copies symlinks as symlinks, and the links under `runs/` are
  absolute `/scratch1/...` paths that do not exist locally. After each phase, `relink` translates every target under
  `REMOTE_BASE` to the matching `LOCAL_BASE` path and rewrites the link as a relative one, so it resolves locally
  without copying and survives the drive being renamed. Links whose target is outside `REMOTE_BASE` are left alone and
  listed in `logs/unresolved_symlinks_<dir>.tsv`. `--copy-unsafe-links` was rejected: it would copy every target,
  including directory links into other runs' output of up to ~2 TB, and break the sharing (one run's `final.data` is
  the `start.data` of six others).
- **Deletion hazard.** Because symlink targets are often other runs' outputs, pruning old runs by age or size can break
  newer runs' provenance. Check inbound links before deleting anything.

## Config and state

`nas.sh` always loads the `nas.config` next to it and stops if there is none. Two copies of the pair are kept in sync
by hand: this one (versioned, edit and commit here) and the deployed one on the drive
(`/Volumes/Elements/nas.sh` and `nas.config`, the one you run). After changing either, copy it across. Per-directory
state (`manifests/*.tsv`) and rsync logs (`logs/`) are written next to whichever copy ran (override with
`MANIFEST_DIR`, `LOG_DIR`), so running the drive's copy keeps one shared set of state.

## Verification

No tests yet. Untested: `nas.sh`. `--dry-run` rehearses a sync without transferring, which is the check to make before
a change goes into the drive's copy. A test would run `sync` and `relink` between two local directories (rsync to a
temporary "remote"), with symlinks inside and outside `REMOTE_BASE`, and check the phases, exclusions and relinked
targets.

### Last verified

- none: no test covers this folder yet
