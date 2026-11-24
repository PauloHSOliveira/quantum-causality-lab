# Sprint 4.22 — Adaptive cuts and numerical spectral dual search

## Mathematical contract

At fixed noise eta=lambda=1/2, start with ABAB. A covariant physical FO4 comb has positive semidefinite Schur blocks X_j and weighted physical trace sum_j (2j+1) Tr(X_j)=64. Let M collect all five causal equality stages plus a finite list of necessary scalar switch equality cuts, with right-hand side b. Pairings are unweighted Hilbert–Schmidt in the reduced coordinates. For Hermitian causal multipliers and real scalar cut multipliers y, form H=M* y. Since H_j >= m(2j+1) I with m=min_j lambda_min(H_j/(2j+1)), every PSD trace-normalized candidate satisfies

    <y,M(X)-b> >= 64 m - <y,b>.

Exact positivity of a rigorously lower-bounded margin would contradict the full equality system, hence exclude that FO order at the fixed noise point. The converse is not guaranteed by a limited-cut or finite-iteration search.

The implementation uses floating-point kernels/eigenvalues only. A positive numerical margin is a candidate for subsequent rigorous coefficient and PSD-bound validation, NOT an infeasibility certificate. No numerical margin is interpreted as a rigorous lower bound. Even an exact exclusion of ABAB alone would not exclude the FO union, MIX, or QC-CC.

## Implementation

- Select normalized Hermitian residual directions from a deterministic pool of representative pairs; add one necessary scalar equality per round.
- Search the unit ball of causal/cut multipliers via projected subgradient ascent on the concave spectral margin. The minimum over the PSD trace slice is attained by a weighted rank-one eigenvector; averaged minimizers select the next cut. These trial matrices need not satisfy causal equalities.
- Keep the best evaluated margin, including zero. Bounded iteration/cut/scan counts; soft wall deadline checked between operations, not a hard memory/time watchdog.
- Persist exact selected pair indices, cut directions and multipliers in a SHA-256-bound NPZ; separate verifier rebuilds coefficients and recomputes the numerical margin without rerunning the search.
- No conic solver, no full 77-pair matrix, no exact certificate construction. A nonpositive margin means only that this search found no separation.

## Mac

Run after pulling and activating the existing environment:

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_dual_search.py -o addopts='' -q
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_dual_search.py --output evidence/s422-abab-preflight.json
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_fo4_dual_search.py --run-search --order ABAB --eta .5 --lam .5 --rounds 2 --iterations 20 --scan-pairs 8 --max-seconds 180 --output evidence/s422-abab-dual-search.json
    OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_dual_search.py evidence/s422-abab-dual-search.json

The new regression suite has not been run in the full checkout at publication; run it before the experiment. Retain the JSON and dual NPZ together. Numerical consistency is not mathematical proof. QCS-01 UNKNOWN.
