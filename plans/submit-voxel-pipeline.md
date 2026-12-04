# The voxel submit script, and a commit gate that sees tests of shell scripts

**State:** draft (only the owner sets `approved`; code may follow once it is committed approved)

## Goal

`submit_voxel_pipeline.sh`, which runs the voxel analysis on trajectories already on disk, is committed with its test.

The gate refuses it today. It pairs a script with a test by the file names in the test's strings, and it only reads names
ending in `.py`. So a shell script in `analysis/` never has a test, and no `Verified-by:` line can name one.

## Scope

- `tools/repo_check.py`
- `tools/tests/test_repo_check.py`
- `tools/tests/baselines/debt.json`
- `tools/README.md`
- `analysis/shock/from_trajectory/submit_voxel_pipeline.sh`
- `analysis/shock/from_trajectory/test_submit_voxel_pipeline.py`
- `analysis/shock/from_trajectory/README.md`

## Approach

1. `referenced_names` in `tools/repo_check.py` also reads names ending in `.sh`. Nothing else in the gate changes.
   Rejected: exempting shell scripts from pairing, which would let them change untested.
2. Commit the submit script and its test, both already written.

## Verification

### Known answer

In `test_repo_check.py`, a small repository with a shell script in `analysis/`:

- committed with a test that names it: allowed
- committed with a test that does not name it: refused by the pairing rule

### Invariants

The existing gate tests pass unchanged, so Python scripts are paired as before.

### Independent implementation

n/a: the rule is a name match, and the known answers above cover both outcomes.

### Regression

`test_debt_matches_baseline`. If the change moves any debt entry, the baseline is regenerated in the same commit and the
moved entries are listed in its message.

### Tolerances and sources

n/a: every check is exact.

### Slow checks

n/a: the gate's tests take under a minute.

### Done when

The submit script and its test are committed through the hooks, and the READMEs' `## Verification` sections name them.

## Out of scope

- SLURM scripts, which the gate does not treat as code.
- Any other change to the gate.
