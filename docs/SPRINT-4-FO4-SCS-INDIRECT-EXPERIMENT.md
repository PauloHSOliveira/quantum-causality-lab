# Sprint 4.16 — Guarded SCS indirect FO4 calibration

**Status:** candidate runner, tested without an FO4 conic solve. **Scientific status:** QCS-01 `UNKNOWN`.

## Why SCS?

The calibration has known analytic maximum **16**, but **is not the quantum-switch simulation constraint**. Four slots are represented by the six SU(2)-invariant Hermitian PSD sectors `[168, 360, 300, 140, 36, 4]`, linked by the full FO4 causal equations. The Mac CVXPY/SCS canonicalization succeeded on 2026-11-21: `A.shape=(581192,268736)`, `A.nnz=864272`, 33.62 s, peak sampled worker RSS 648.45 MiB. No FO4 solver was run in that probe.

The two-slot FO calibration has independently passed SCS and Clarabel numerical verification. On the user's Mac, FO2 SCS took 0.082 s for solve and peaked at 131.94 MiB process RSS vs Clarabel 1.621 s and 705.58 MiB. These small-size results **do not establish** FO4 convergence, accuracy, or memory requirements.

## Approach

Separate subprocess under `psutil` RSS/time watchdog; explicit risk opt-in, small default limits. The SCS run uses **sparse-indirect linear solves** via `use_indirect=True`, to avoid sparse-direct factorization. SCS still performs PSD eigenprojections on the six blocks and may require substantial memory or time; there is no matrix-free formulation and the watchdog is not a hard resource ceiling. This changes only the numerical linear algebra method, **not** the mathematical FO4 constraints.

The implementation is separate from Sprint 4.15 Clarabel source and report schema. A separate verifier checks source SHA-256, witness NPZ hash and numerical causal/PSD/objective metrics without invoking CVXPY/SCS. For successful results it requires a near-16 objective, PSD/causal residuals within the existing `1e-5` threshold, and SCS status `optimal` or `optimal_inaccurate`. Neither proves exact PSD feasibility, dual optimality nor QCS-01.

SCS solver options: `use_indirect=True`, `normalize=True`, `acceleration_lookback=10`, `eps_abs=eps_rel=1e-5`, `max_iters=2000`. The numerical verification is a separate acceptance gate: solver-reported `optimal` **is never sufficient by itself**. SCS residuals and gap are recorded from `solver_stats.extra_stats.info` where available, but not used as a dual certificate.

## Mac commands

Run from repository root within `.venv312`:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_guarded_scs.py -q

# Safe preflight: NO solver, NO monitored child.
OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_guarded_scs.py \
  --output evidence/s416-fo4-scs-preflight.json
OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_guarded_scs.py \
  evidence/s416-fo4-scs-preflight.json
```

An actual FO4 attempt requires explicit authorizations. First ensure **at least several GiB of free RAM beyond the configured RSS** and do not run other heavy tasks. Start conservatively, preserve any JSON, inspect memory and status, then tune only after reviewing the result:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python scripts/run_qcs01_fo4_guarded_scs.py \
  --allow-fo4-solve \
  --acknowledge-high-memory-risk \
  --rss-limit-mib 4096 \
  --wall-limit-seconds 600 \
  --max-iters 2000 \
  --eps-abs 1e-5 --eps-rel 1e-5 \
  --output evidence/s416-fo4-scs-guarded.json

OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_guarded_scs.py \
  evidence/s416-fo4-scs-guarded.json
```

If a valid numerical witness is produced, retain both JSON and `s416-fo4-scs-guarded.witness.npz`. A watchdog timeout or RSS kill is **not** evidence of mathematical infeasibility. `solver_executed:false` in terminated parent reports means no successful solver return was verified, even though the `SOLVER_STARTED` checkpoint may confirm a running solver.

## Audit limitations

- The source-code tests are solver-free and validate the gate, watcher, report provenance, analytic fixture and tampering rejection. They **do not prove** that CVXPY/SCS can solve FO4.
- `A.shape` and `A.nnz` matching Clarabel show compatible canonical matrix sizes and sparsity counts, not bitwise equality of numeric entries.
- Internal solver memory and time can be much higher than canonicalization.
- The PSD projection and convergence iteration count may dominate performance of SCS indirect.
- On numerical failures, do not widen feasibility tolerance just to force a pass; examine true eigenvalue and causal residuals first.
