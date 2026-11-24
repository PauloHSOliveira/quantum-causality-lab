# S5.4.3 — Fixed-switch spectral dual refinement

The continuation replay passed, with raw margin -0.03890539521194447,
normalized margin -0.040255679820204615, and beta -0.5881223791203862.
The weighted spectral floor was -0.009797308973942667.
A strictly positive raw margin requires every branch floor > beta/64
(approximately -0.009189412174), for this fixed shared switch dual.

Instead of another primal AL run, freeze Y and its beta, and maximize
each order's numerical floor by adjusting only its own causal multiplier.
For a minimizing trace-64 atom X, g=D(X) is a supergradient of the
order's raw margin F(z). To achieve a target m, all successful z'
must satisfy <g,z'-z> >= m-F(z). Project toward this necessary
half-space with step (m-F(z))/||g||^2, capped by update norm.
Each order retains its highest raw margin and associated multiplier.
Their combination is valid because the switch multiplier is identical.
The common raw margin cannot decrease beyond numerical roundoff;
the normalized margin need not improve because multiplier norms change.
This is numerical refinement, not a proof of convergence or feasibility
at a fixed Y. If unsuccessful, optimize Y jointly or use a bundle method.

Tests:
    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_mix_dual_polish.py -o addopts='' -v

Run:
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_dual_polish.py --polish evidence/s542-mix-continuation.json --iterations 1000 --target .002 --max-step .1 --max-seconds 600 --output evidence/s543-mix-dual-polish.json

Replay:
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_dual_polish.py --verify evidence/s543-mix-dual-polish.json --output evidence/s543-mix-dual-polish-replay.json

Keep the source report and its NPZ in the same evidence directory.
The new NPZ stores only dual arrays. Replay checks origin hashes,
replays its numerical witness, and verifies the shared Y is unchanged.
It recomputes the full common dual margin without rerunning polishing.
No claim of independent arithmetic or rigorous exclusion.
All historical verifier and optimizer sources are unchanged.
Four new regression tests and the experiment are pending local execution.
