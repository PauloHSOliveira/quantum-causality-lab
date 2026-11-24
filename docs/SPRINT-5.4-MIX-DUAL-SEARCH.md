# Sprint 5.4 — Numerical common dual search

S5.3: 26 tests passed, eight-pair probe PASS, 206389248 kernel bytes,
forward 0.061 s, adjoint 0.097 s, RSS snapshot 434.92 MiB.

Use the S5.3 unscaled real-coordinate linear map M on the full
36-sector weighted trace slice. Let c=D(X), s=L(X)-S, N=pair count.
The augmented objective is ||s||²/(2N)+<z,c>+rho||c||²/2.
Its equality-space direction is y=(z+rho*c,s/N); the archived
switch multipliers are already in the unscaled coordinate convention.
For any y, numerical support gives 64 min_sigma,j2 eig_min(H_sigma,j2/(j2+1))
minus <Y,S>. Normalize only by the unscaled real Frobenius norm of y.
This is NOT the same normalized residual metric as S4.24 FO. The sign
of a rigorously certified raw margin is the meaningful exclusion criterion.

The inner FW oracle spends the full trace budget in a single order and
sector; quadratic line search preserves the trace slice and PSD in
exact arithmetic. It does not preserve causality. The best normalized
direction is retained separately from the final primal iterate.
No positive margin found is inconclusive, not a feasibility certificate.

Run 6 new tests:
    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_mix_augmented.py -o addopts='' -v

First smoke (150 steps max):
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_augmented.py --run-search --pairs 8 --outer 3 --inner 50 --max-seconds 180 --output evidence/s504-mix-smoke.json

Replay without optimization:
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_augmented.py --verify evidence/s504-mix-smoke.json --output evidence/s504-mix-smoke-replay.json

If no positive margin, consider 20 x 200 with an 1800 s soft deadline,
new filename, subject to measured cost. Preserve both NPZ and JSON.
The cache budget and available RAM check are not hard process limits.
The replay validates provenance and recomputes final primal metrics
and the saved dual, not optimization history. New tests and runs
are pending local execution. MIX and QCS-01 stay UNKNOWN even on
positive numerical separation until a full interval proof is built.
