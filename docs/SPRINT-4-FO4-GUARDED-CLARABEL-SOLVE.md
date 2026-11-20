# Sprint 4.15 — Guarded four-slot SU(2) Clarabel calibration

**Version:** `0.4.15a1`. **Scientific status:** `QCS-01 UNKNOWN`.

This sprint adds an explicitly opted-in Clarabel **solver** runner for the previously canonicalized four-slot (FO4) SU(2)-covariant fixed-order quantum comb. The solved task is a **known-answer control-phase calibration** with all four unknown boxes replaced by identity channels. **It is not a quantum-switch simulation test** and does not contain the 1,225 frozen-basis constraints.

## Formulation and expected optimum

The terminal covariant comb consists of six Hermitian PSD sector variables of dimensions `[168, 360, 300, 140, 36, 4]` (268,736 real Hermitian parameters). The full five-level causal map and linear control-phase objective come from Sprints 4.13–4.14, using the `QCL-MATH-001/v0.2.1` unnormalized input⊗output Choi convention. The canonical Clarabel `A` was measured in both Mac and Colab environments as **581,192 × 268,736** with **864,272** nonzero entries. The protected worker aborts if these figures change.

For `J_Z` the external Choi of `Z_control ⊗ I_target`, with all four inserted channels equal to identity, maximize the overlap `Tr(J_Z L_id(W))`. This value is **not constant** on the feasible set: the coherent-control identity strategy attains **0**, while the control-phase FO strategy attains **16**. For any CPTP output, the target Choi has largest eigenvalue 4 and the output Choi has trace 4, so 16 is an **analytic upper bound**. The bound is physically attained. An `optimal` solver status with value close to 16 would be an integration success for the FO4 solver, *not* a QCS-01 result.

## Operational safeguards

- Default CLI: **no solve, no worker**. Both `--allow-fo4-solve` and `--acknowledge-high-memory-risk` are required.
- Each run starts one separate process under `psutil` monitoring with an exclusive local lock and threaded BLAS limited to 1.
- Default watchdog: **6,144 MiB sampled RSS, 900 seconds**, configurable within validated ranges. The parent checks available RAM before launching.
- The watchdog is **not a hard limit**: transient peaks between samples may exceed its threshold, Linux OOM may kill the worker, and RAM measured during canonicalization does **not** predict memory consumption of Clarabel's sparse-direct factorization. Do not run other memory-intensive jobs concurrently.
- The worker emits checkpoint stages `WORKER_STARTED`, `MODEL_ASSEMBLED`, `CANONICALIZED`, `SOLVER_STARTED`, `SOLVER_RETURNED`, `NUMERIC_WITNESS_VALIDATED`, `WORKER_COMPLETED`. A killed run retains its last checkpoint and sampled RSS in the top-level JSON.
- A successful solver result produces a **compressed NPZ witness** containing exactly the six blocks and its SHA-256 checksum. The separate verifier recomputes the causal/PSD residuals and objective without CVXPY/Clarabel solver calls. Source-file SHA-256 values are also checked.
- Failed or terminated runs remain `QCS-01 UNKNOWN`. `optimal_inaccurate` is only a numerical result; a tiny negative PSD eigenvalue permitted by tolerance is not a rigorous PSD proof.
- No rigorously verified **dual optimum, duality gap, infeasibility or optimality certificate** is claimed. The `solver_dual_objective` is intentionally `null`. The analytic upper bound 16 is independently known, but a numerical witness close to 16 is not automatically a rigorous primal certificate.

## Colab commands

Use the SSH shell **inside the same Colab runtime** with the repo already cloned via GitHub SSH:

```bash
cd /content/quantum-causality-lab
git pull --ff-only origin main
python -m pip install -e '.[dev,sdp,benchmark]'

OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_guarded_solver.py -q

# Guaranteed safe default: NO worker and NO solver.
OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_guarded_solver.py \
  --output evidence/colab-fo4-guarded-preflight.json
OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_guarded_solver.py \
  evidence/colab-fo4-guarded-preflight.json
```

Once tests pass, there is enough free RAM (Colab previously reported ~11.7 GiB available), and **only when explicitly deciding to attempt a resource-intensive solve**, run:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python scripts/run_qcs01_fo4_guarded_solver.py \
  --allow-fo4-solve \
  --acknowledge-high-memory-risk \
  --rss-limit-mib 6144 \
  --wall-limit-seconds 900 \
  --solver CLARABEL \
  --output evidence/colab-fo4-calibration-guarded.json

OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_guarded_solver.py \
  evidence/colab-fo4-calibration-guarded.json
```

The independent verifier accepts both successful numerical witnesses and well-formed failure/timeout reports, but **only** successful witness results will return `valid_numeric_fo4_calibration=true`. A timeout, memory termination, or `FO4_SOLVER_WORKER_FAILED` does not imply mathematical infeasibility.

If the solver succeeds, **copy both files** into the mounted Drive (not `/content/drive` unless the mount is actually active):

```bash
mount | grep '/content/drive' || echo 'Google Drive NOT mounted in this shell'
mkdir -p /content/drive/MyDrive/QuantumCausalityLab/evidence
cp -v evidence/colab-fo4-calibration-guarded.json \
  /content/drive/MyDrive/QuantumCausalityLab/evidence/
# A compressed witness only exists for a numerically validated solve.
if [ -f evidence/colab-fo4-calibration-guarded.witness.npz ]; then
  cp -v evidence/colab-fo4-calibration-guarded.witness.npz \
    /content/drive/MyDrive/QuantumCausalityLab/evidence/
fi
sync
```

Do not call `google.colab.drive.mount()` from standalone `python` in the SSH terminal; it needs a Colab notebook kernel's credentials. Verify `mount` output before writing Drive copies.

## Local tests

Thirty-four solver-free tests passed in an isolated development environment (NumPy/SciPy/pytest/psutil). They cover opt-in denial, invalid limits, one mocked subprocess watchdog termination, analytic FO4 witnesses saved as **test fixtures**, SHA-256/NPZ tampering detection and solver-free CLI verification. **No Clarabel FO4 solve has been run yet.** Report the actual Colab result independently before claiming a completed four-slot calibration.

## Research gate

Passing this Sprint means the guarded FO4 **calibration** can solve and its physical witnesses can be checked. It is a prerequisite, not sufficient evidence, for a reduced feasibility test on the quantum switch. The future research task must build exact universally equivalent 35×35 switch constraints (including group symmetrization proof), then FO/MIX/QC-CC separate SDPs with appropriate primal/dual certificates. `QCS-01` remains `UNKNOWN`.
