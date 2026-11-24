# S6.5.3 — Global adaptive dual polishing

The operator reported successful S6.5.2 continuation replay, including
the original numerical witness. Best raw margin -0.03440651277460727,
normalized margin -0.03836165411053862, maximum causal residual
0.0012001151192069567 and maximum switch residual 0.5532354633312477.
No positive margin or feasibility proof has been obtained.

Fix the shared switch multiplier Y from that continuation. On the
global PSD trace-64 slice K, optimize the concave function

    F(z) = min_{X in K} <z,E(X)-b_E> + <Y,L(X)-S>
         = 64 min_{o,j2} lambda_min(H[o,j2]/(j2+1))
             - <z,b_E> - <Y,S>.

Here H=E* z+L* Y. The switch term can be cached once using ZERO causal
multipliers. All 19 shared-history families are updated together.
For any minimizing atom X, g=E(X)-b_E gives the supergradient
inequality F(z') <= F(z)+<g,z'-z>. Thus reaching a target tau
requires <g,z'-z> >= tau-F(z). Take a bounded numerical projection
onto this necessary half-space. Use tau=.002 and cap .1 as
exploratory choices; no convergence or target-attainment guarantee.
The best raw margin is retained, not necessarily the best normalized
margin. A positive margin remains a numerical candidate.

The root RHS must appear in both F and g. A pure root identity gauge
cannot create positive separation. Recompute the best candidate
using the full joint adjoint. Replay verifies the complete numerical
cold/warm/polished chain, exact equality of the shared switch array,
source/witness hashes, and the raw and normalized margins. Replay
does not verify the optimization trajectory or rigorous PSD bounds.
Resource caps are coefficient budgets and the deadline is soft.
No historical sources modified.

Run:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_augmented.py tests/test_qcs01_qccc_continuation.py tests/test_qcs01_qccc_dual_polish.py -o addopts='' -v --junitxml=evidence/s653-qccc-dual-polish-tests.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_dual_polish.py --polish evidence/s652-qccc-continuation.json --iterations 1000 --target .002 --max-step .1 --max-seconds 600 --output evidence/s653-qccc-dual-polish.json

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_dual_polish.py --verify evidence/s653-qccc-dual-polish.json --output evidence/s653-qccc-dual-polish-replay.json

Keep the cold and warm reports with their .qccc.npz files, and the
polished report with its .dual.npz. Eight new tests, 23 combined
with S6.5 and S6.5.2; not executed in the authoring environment.
QC-CC and QCS-01 remain UNKNOWN. Independent mathematical review
and interval certification are still outstanding.
