# S6.5.2 — Verified adaptive warm start

The S6.5 intensive replay supplied by the operator reports numerical
provenance and witness verification, raw dual margin -0.06547314113889985,
normalized margin -0.08974230767200496, maximum causal residual
0.0058174591030113075, and maximum switch residual 0.6044461674258762.
QC-CC and QCS-01 remain UNKNOWN. The cold test XML and actual search
artifacts must be archived; the pasted replay is not their replacement.

Start a new augmented-Lagrangian run from the verified final primal
and the causal component of its best archived dual. This is a heuristic
warm start, not an exact checkpoint restart. The prior complete best
direction is retained as a baseline, so the best normalized margin
cannot decrease within this run, up to numerical replay tolerance.
The raw margin need not improve monotonically.

The objective, affine tree residual and global spectral oracle remain
unchanged. In particular the dual RHS includes the causal root and the
switch term; initial causal multipliers are copied from the seed, not
initialized by adding the root RHS. Reuse the same eight frozen pairs.
Choose rho=10, rho_max=100, 20 outer rounds and up to 300 inner steps
per round as an exploratory continuation configuration, not a proven
optimal schedule. The deadline is soft and excludes some setup costs.

The warm report pins the original report and witness SHA-256. Replay
reconstructs both the cold and warm numerical witnesses without an
optimizer, checks the seed metrics and verifies no decrease in best
normalized margin. It does not reproduce the optimization trajectory.
The replay may temporarily hold two kernel caches; cache caps and
headroom checks are not hard limits on process RSS.

Run:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_augmented.py tests/test_qcs01_qccc_continuation.py -o addopts='' -v --junitxml=evidence/s652-qccc-continuation-tests.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_continuation.py --resume evidence/s605-qccc-intensive.json --pairs 8 --cache-limit-mib 384 --outer 20 --inner 300 --rho 10 --rho-max 100 --max-seconds 1800 --output evidence/s652-qccc-continuation.json

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_continuation.py --verify evidence/s652-qccc-continuation.json --output evidence/s652-qccc-continuation-replay.json

Keep the origin and continuation reports and both .qccc.npz archives
in the same directory. The origin must be from the S6.5 search schema.
If a positive margin is found, proceed to interval certification;
otherwise assess shared-history causal dual polishing and other search
directions. MIX's independent per-order polishing cannot be copied
unchanged because adaptive causal multipliers are shared by leaves.

Six new tests and the search are pending local execution. No historical
hash-bound source changed. A negative margin establishes neither
feasibility nor infeasibility. Independent mathematical review remains
pending.
