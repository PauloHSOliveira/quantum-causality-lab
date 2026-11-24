# Sprint 4.29 — Order-parametric interval verification

S4.28 operator-run evidence: AABB, eta=lambda=1/2, eight frozen pairs,
6000 steps, 278.246 s, raw margin 0.056061425335601656, normalized
0.13122106171959422. Numerical replay passed; no rigorous certificate yet.
Expected original witness SHA-256:
eca558e59b53dbcb4c5783e5366efd9f1d45e387c12646e557e213c0414b5a2d.

The S4.25 source files remain byte-for-byte unchanged. The new module
uses the existing exact Arb primitives and reconstructs the ordered
product J_A/J_B at the four physical slot positions; the switch target,
causal adjoint, trace weights and positivity argument are unchanged.
The new CLI requires an explicit order matching the source report,
rejects existing output files, checks provenance and uses the existing
guarded subprocess model. Supports the frozen eight pairs at half noise,
unit weights and unbalanced stages only. It does not run an optimizer.

Run tests before real certification:

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_order_ball_certificate.py tests/test_qcs01_fo4_ball_certificate.py -o addopts='' -v

Expect 21 tests with python-flint installed, including all six exact
slot products and three representative four-slot adjoint comparisons.
These regressions have not been executed in the authoring environment.

Then run:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_qcs01_fo4_order_ball_certificate.py evidence/s428-aabb-al-intensive.json --order AABB --run-certification --acknowledge-high-memory-risk --precision-bits 96 --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s429-aabb-certificate-96bit.json

If successful, reproduce at 160 bits with a distinct output name.
Expected raw margin with midpoint shift, if numerical reconstruction
agrees, approximately 0.02803; not a certified value until execution.
AABB_EXCLUSION_CERTIFIED implies BBAA exclusion by the S4.27 exchange
theorem at equal noises, conditional on the exact SU(2)/causal reduction.
An inconclusive result leaves AABB and BBAA UNKNOWN.
FO union, MIX, QC-CC and QCS-01 remain UNKNOWN.
No claim about literature novelty or a diamond-norm lower bound.
