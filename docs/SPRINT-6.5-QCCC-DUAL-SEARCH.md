# S6.5 — Bounded adaptive dual search

S6.4 reported 68 passing tests and an eight-pair operator probe PASS.
This stage attempts numerical separation of QC-CC at eta=lambda=1/2.
It does not certify infeasibility.

Let r=(c,s)=M(X)-b, where b includes the nonzero causal root.
On the positive global trace-64 slice, minimize

    f(X)=||s||^2/(2N)+<z,c>+rho||c||^2/2.

The dual direction is y=(z+rho*c,s/N) in unscaled real Frobenius
coordinates. The spectral oracle minimizes the weighted smallest
eigenvalue of M* y over all 36 leaf sectors. The margin is
64*floor-<y,b>, where <y,b> includes BOTH the causal root and switch
pairings. The FW gap is <y,r>-margin. The line search uses M(atom)-r-b
on both causal and switch spaces. Causal multipliers start at zero.
Update the multipliers and increase the penalty on stalled progress.

The PSD trace slice is a search domain, not the causal feasible set.
The archived final primal need not satisfy causal or switch equalities.
The leaf trace fractions are trace bookkeeping, not adaptive path
probabilities. Select the best evaluated normalized dual margin.
A root identity multiplier alone must give zero raw margin; this is
an explicit regression. A positive numeric margin is a candidate only.
No positive margin found does not imply feasibility.

The search is bounded by iteration counts and a soft wall deadline
checked between iterations; cache headroom is preflight, not a hard
RSS cap. Archive source hashes, frozen pairs, primal, best dual and
reported metrics. Replay reconstructs the operator and recomputes
metrics without optimization. It verifies the archived numerical
witness, not the optimization history or interval inequalities.

Run tests:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_augmented.py -o addopts='' -v --junitxml=evidence/s605-qccc-search-tests.xml

Smoke:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_augmented.py --run-search --pairs 8 --cache-limit-mib 384 --outer 2 --inner 10 --max-seconds 120 --output evidence/s605-qccc-smoke.json
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_qccc_augmented.py --verify evidence/s605-qccc-smoke.json --output evidence/s605-qccc-smoke-replay.json

Intensive, only after successful replay:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_augmented.py --run-search --pairs 8 --cache-limit-mib 384 --outer 20 --inner 200 --max-seconds 1800 --output evidence/s605-qccc-intensive.json
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_qccc_augmented.py --verify evidence/s605-qccc-intensive.json --output evidence/s605-qccc-intensive-replay.json

Keep each report and its .qccc.npz together. Use new output paths.
Nine new tests are pending local execution; no search was executed
by the authoring environment. All previous hash-bound code remains
unchanged. QC-CC and QCS-01 remain UNKNOWN until a valid proof.
