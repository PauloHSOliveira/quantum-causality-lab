# Sprint 4.23 — Matrix-free residual minimization on the weighted-trace PSD slice

S4.22 intensive Mac experiment: 1,600 iterations, eight scalar cuts, all 77 orbit representatives eligible for scanning, 70.16 s, no positive numerical dual margin. The saved dual was trivial; the verifier checked its numerical consistency, not feasibility.

## Method

For the selected orbit set, M collects the complete matrix output equalities and all five causal equality stages, with fixed positive weights. Minimize f(X)=||M X-b||_F²/2 over the compact PSD slice sum_j (2j+1) Tr(X_j)=64. The physical feasible set is contained in this slice; a causal equality is an objective residual until it is exactly zero. Use the minimum-eigenvector linear minimization oracle for the gradient M* r and exact quadratic Frank–Wolfe line search. Optional stage scaling is a heuristic, with no claim of optimal conditioning. Every iterate remains PSD trace-normalized in exact arithmetic.

For r=M X-b and m=min_j lambda_min((M*r)_j/(2j+1)), the minimum scaled residual norm has lower bound (64m-<r,b>)/||r|| for nonzero r. This follows from Cauchy–Schwarz on every trace-slice candidate. The raw signed numerical estimate is retained even when negative. The current primal norm is a numerical upper estimate. No rigorous rounding enclosure is implemented. A positive numerical candidate does not certify infeasibility. An approximate primal residual does not certify exact feasibility. The FW gap is ||r||²-(64m-<r,b>).

Cache only shared-control per-pair kernels, not a dense coefficient matrix. 77 pairs require ~316 MiB of kernel payload, excluding overhead. Default eight pairs; 1..77 supported. Cache payload cap and available-RAM preflight are not hard RSS limits. Search time is a soft limit excluding cache assembly and final audit. A SHA-bound NPZ stores the final trace-slice iterate and the iterate producing the best numerical lower bound. The verifier recomputes both without repeating optimization.

## Mac commands

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_fw.py -o addopts='' -q
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_fo4_fw.py --run-search --pairs 8 --iterations 100 --balance-stages --max-seconds 180 --output evidence/s423-abab-fw8.json
    OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_fw.py evidence/s423-abab-fw8.json

Full-checkout tests and runtime validation pending. This is a different numerical heuristic, not an implementation of bundle optimization or rigorous certificate arithmetic. QCS-01 UNKNOWN.
