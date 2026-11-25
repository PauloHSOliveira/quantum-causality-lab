# S8.1 — Reproducibility and archive closure

Status: implementation ready for operator execution; no new results yet.
Evidence baseline: d8ae8a0869aa841c13480f67aa4199b2df53c64c.
This branch is stacked on the S7.5 manuscript branch so that the exact
code/evidence baseline is preserved. Only the manuscript, supplement,
new runner, runner tests and this protocol are added. The runner
refuses other tracked changes from the evidence baseline.

## Purpose and acceptance

Address the reproducibility concerns of the adversarial manuscript
review before expanding the mathematical result. The original
certificate proofs, witness and all historic artifacts remain unchanged.

- Record the current environment, full installed distribution versions,
  platform, numeric library build configuration, installed solvers,
  dependency consistency and thread limits. The portable version list
  excludes the editable project, which is pinned by commit. Non-index
  dependencies require separate provenance; the runner refuses them.
- Run the complete pytest suite and retain stdout/stderr and JUnit XML.
  Every testcase identity in the three archived suites (866 + 45 + 15)
  must be present. Only historically recorded skips are accepted, and
  no critical proof-review regression may be skipped. Include all
  new orchestration tests.
- Rerun S6.7 archive integrity and S7.4 rational-bound audits.
- Reconstruct the original interval certificate at 96 and 160 bits
  and the alternative interval certificate at 96 bits using the
  archived witness. No optimization. Require all 108 sector checks,
  exact positive lower margins, matching scope, source hashes, input
  hashes and successful workers. Retain console and worker logs.
- Recompute the operational lower bound from the fresh conservative
  minimum margin and the archived audited rational multiplier norms.
  Compare the result to the archived bound; report any difference.
- Bind execution commit, results and the complete generated flat
  artifact inventory to a SHA-256 manifest. Verify the package again.

This is an internal reproduction on the current environment, not an
external replication, a historically exact environment recovery,
a verified proof assistant, or a hash-locked wheel archive. The
original environment cannot be reconstructed retrospectively unless
an actual historical snapshot exists. The requirements file records
versions, not platform-specific binary artifact hashes. No
independent arithmetic implementation is introduced in this sprint.

## Operator commands

From the repository root using the existing Python 3.12 environment:

    git fetch origin
    git switch research/s8.1-reproducibility
    git pull --ff-only origin research/s8.1-reproducibility

    source .venv312/bin/activate

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_s801_reproduction.py -o addopts='' -v

Expected 15 orchestration tests (13 original + 2 recovery gates). These tests exercise endpoint and
archive gates, not interval reconstruction.

Use a new directory; the runner refuses overwrites:

    python scripts/run_s801_reproduction.py --output evidence/s801-reproduction-mac

The runner requires a clean tracked checkout and no unrelated
nonignored untracked files. Do not delete historical logs or evidence
to satisfy this check; preserve them elsewhere or use a clean worktree.
The historical certificates request a sampled RSS watchdog of 4096 MiB
and a wall limit of 1800 seconds each; the preflight requires available
RAM headroom. These are not hard OS resource limits. The full suite
has a 1800-second subprocess timeout. Stage output is written to files,
not streamed in full to the console.

Expected final status S801_REPRODUCTION_PASS, 108 positive sector
checks, zero optimizer calls and no new skips. The archived suites
contain 926 testcase identities in total, including three historically
skipped optional backend cases; with the 15 new orchestration tests,
the expected total is 941 (938 pass and three historical skips if all
three remain skipped). The actual JUnit inventory is authoritative.
A failure, interruption, missing dependency, resource termination,
or inconclusive verification leaves an incomplete package. Do not
interpret an incomplete run as feasibility or a successful reproduction.

Check the saved package without rerunning certificates:

    python scripts/run_s801_reproduction.py --verify-only evidence/s801-reproduction-mac

This checks manifest consistency, recorded endpoint inequalities,
JUnit inventories and reported results. It does not independently
reconstruct the interval matrices or authenticate the producer.

## Preserve logs and evidence

The repository ignores *.log by default. Inspect the generated
files before pushing: stdout, JUnit and numerical build configuration
can contain local paths, machine identifiers or other private data.
Do not publish secrets. If redaction is necessary, retain the original
privately and create an explicitly documented redacted copy with a
new manifest rather than silently editing a successful package.

After reviewing the files and obtaining PASS:

    git add evidence/s801-reproduction-mac/
    git add -f evidence/s801-reproduction-mac/*.log
    git diff --cached --stat
    git commit -m "evidence: reproduce full QCS-01 certificate on recorded environment"
    git push origin research/s8.1-reproducibility

The forced addition is intentionally limited to this one reproduction
directory. Do not use git add -f on the whole repository.

If original historical worker logs still exist locally, preserve them
separately, under their original names, without claiming they were
regenerated by the new run. New reproduction logs do not authenticate
historical time/RSS measurements.

## Publication gate

Do not mark S8.1 complete until the package is available in the
repository and all gates have been verified. Subsequent manuscript
revision must distinguish historical versus fresh runs, remove or
qualify historical resource measurements without corresponding logs,
describe the alternative verifier as a second code path with shared
dependencies, and record the still-open independent external review.
No novelty or proof-assistant claim follows from S8.1.


## Recovery of interrupted final-stage attempt

If a Ctrl+C interrupts reference-96, the isolated worker may still
write to its log after the incomplete manifest was generated. Do not
rewrite that manifest or delete the original evidence. Before retrying,
check that no certificate processes remain:

    pgrep -fl 'verify_qcs01_qccc_(ball|reference)_certificate.py'

After updating this branch, recover into a new output directory:

    python scripts/run_s801_reproduction.py --recover-from evidence/s801-reproduction-mac --output evidence/s801-reproduction-mac-recovered

Recovery refuses active certificate processes, validates all completed
stage hashes against the previous manifest, tolerates drift only in
the interrupted reference-96 artifacts, and checks the archived
original certificate inequalities. It records the previous execution
commit, previous manifest and previous summary, recaptures the
environment and checks its recorded versions/configuration, reruns the
15 orchestration tests, and reruns only reference-96. The earlier full
suite remains associated with its actual execution commit; this is not
a new monolithic full-suite run at the recovery commit. All scientific
source files remain unchanged. If any completed artifact is missing
or altered, or the recorded environment differs, recovery fails closed.

Verify with:

    python scripts/run_s801_reproduction.py --verify-only evidence/s801-reproduction-mac-recovered

Archive the recovered package using the earlier scoped git add and
git add -f commands with the recovered directory name. Preserve the
incomplete directory separately; do not present its manifest as valid.
