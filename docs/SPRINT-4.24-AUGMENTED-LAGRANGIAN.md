# Sprint 4.24 — Augmented Lagrangian on the FO4 trace slice

## Motivation and baseline

S4.23 validated 22 tests on Mac. For eight fixed ABAB pairs, eta=lambda=1/2, 100 FW iterations:

| Configuration | Max switch residual | Max causal residual |
|---|---:|---:|
| Balanced, weight 1 | 0.2049038196 | 2.8723963438 |
| Unbalanced, weight 1 | 0.7381055751 | 0.2793188299 |
| Balanced, weight 10 | 0.3412864259 | 1.6481723456 |

All three numerical replays passed, none proved feasibility or separation. The signed dual estimates under different scalings are not directly comparable. Fixed penalties have not been disproved as convergent methods.

## Method

Minimize switch squared residual on the PSD weighted-trace slice with causal equations C X=b as augmented-Lagrangian constraints. The existing cached operator gives scaled causal residual c and scaled switch residual s. Use

    L_rho = ||s||²/2 + <Y,c> + rho ||c||²/2
    gradient direction = (Y+rho c, s)

The inner FW atom minimizes the linear gradient on the PSD trace slice by weighted sector eigendecomposition. Along the segment, exact quadratic line search uses curvature ||delta_s||²+rho||delta_c||². At the end of each outer round, update Y <- Y+rho c. Increase rho by growth (capped at rho_max) when the scaled causal norm fails to decrease by progress_ratio relative to the previous round. Default unbalanced stages, rho=1, cap=100, 5 outer rounds x up to 20 FW steps. This heuristic with inexact inner solves does not guarantee a finite-step feasible solution. The AL objective is not comparable across rounds with different multipliers or penalties.

Report both raw maximum residuals and scaled norms. For any equality direction y=(Y+rho c,s), the existing spectral inequality gives a signed numerical lower estimate of the minimum scaled joint residual norm. Retain the best direction including negative values. Positive numerical estimates are candidates for rigorous enclosure, not certificates. No conic solver.

A SHA-bound NPZ stores the initial and final PSD trace-slice points and the best dual direction. The verifier recomputes residuals, PSD/causal audit and dual margin without replaying the optimization history. Optional warm start loads the primal iterate from a verified S4.23 report on the same physical problem, with fresh zero causal multipliers. Its origin is verified at load time; later S4.24 replay checks the stored initial point rather than requiring the old archive. Cache cap and RAM preflight are not hard RSS guards. The soft search deadline excludes setup and final audit.

## Mac commands

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_fw.py tests/test_qcs01_fo4_augmented.py -o addopts='' -q
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_fo4_augmented.py --run-search --pairs 8 --outer 5 --inner 20 --rho 1 --rho-max 100 --max-seconds 180 --output evidence/s424-abab-al100.json
    OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_augmented.py evidence/s424-abab-al100.json

Optional continuation after the controlled comparison (S4.23 warm start):

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_fo4_augmented.py --run-search --pairs 8 --outer 10 --inner 100 --rho 1 --rho-max 100 --warm-start evidence/s423-abab-fw8-unbalanced.json --max-seconds 300 --output evidence/s424-abab-al-warm.json

Full-checkout tests and actual Mac search pending at publication. All scientific classification remains UNKNOWN.
