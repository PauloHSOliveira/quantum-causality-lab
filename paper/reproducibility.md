# Reproducibility supplement

Companion to [manuscript.md](manuscript.md), v0.1.

## 1. Evidence baseline

Use commit `d8ae8a0869aa841c13480f67aa4199b2df53c64c` of
https://github.com/PauloHSOliveira/quantum-causality-lab.
The manuscript branch adds documentation only. Verification does
not require rerunning numerical optimization or modifying proof
sources. All commands below run from the repository root.

| Archived file (under evidence/) | SHA-256 |
|---|---|
| s653-qccc-dual-polish.json | 4caaec3175fc70206899827710bfef72d3e1a4c9cc2b7dba606fabfb1a9a5c03 |
| s653-qccc-dual-polish.dual.npz | 058d654f89d17edd34024451ef1094ce8b919f505eab759204d0d0a3ead1026f |
| s606-qccc-certificate-96bit.json | 11ca8cf87906425d16b5c248c989f72e7ab77206e03037bbf80d7e8a66b7b083 |
| s606-qccc-certificate-160bit.json | 1021978d5780950e5ea324e53932122af62fcc0dc177aa9970c1b4e439199f58 |
| s703-qccc-reference-certificate-96bit.json | 53b7de8e376a3225b2c91ae136f268f9759813392bf4755b5f26660339c440ac |

The operational-bound report is
`evidence/s704-qccc-error-bound.json`, Git blob
`7564c5a9bcc2e0995006b43ea7897031d7ea2b57`.
Its regression XML is
`evidence/s704-qccc-error-bound-tests.xml`, Git blob
`a4702190a8a780cce04cda562feff66f08b38e1a`.
The earlier candidate reports and witnesses are retained under s605
and s652; the original verifier uses them for numerical replay.

## 2. Environment

A POSIX system is required for the guarded certificate runners
(fcntl locking, process groups). The reported local test run used
macOS, Python 3.12.16 and pytest 9.2.0. The alternative certificate
reports python-flint 0.9.0. A complete dependency freeze for the
original environment has not been archived. The following installs
the declared extras with the reported FLINT version; it is not an
identical environment reconstruction.

```bash
git clone https://github.com/PauloHSOliveira/quantum-causality-lab.git
cd quantum-causality-lab
git checkout d8ae8a0869aa841c13480f67aa4199b2df53c64c

python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev,sdp,certification]' 'python-flint==0.9.0'
python -m pip freeze > /tmp/qcl-reproduction-pip-freeze.txt

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

mkdir -p replay
```

Use fresh filenames each time. Do not overwrite evidence.
The runner below requests a 4096 MiB sampled-RSS watchdog and
1800-second wall watchdog; it requires at least 5120 MiB available
RAM at preflight. The watchdog is not a hard OS memory cap.

## 3. Check archive and regressions

```bash
python scripts/audit_s607_qccc_evidence.py
python -m pytest \
  tests/test_audit_s701_qccc_leaf_paths.py \
  tests/test_audit_s702a_qccc_schur_basis.py \
  tests/test_audit_s702b_qccc_causal_coefficients.py \
  tests/test_audit_s702c_qccc_quantum_links.py \
  tests/test_qcs01_reference_certificate.py \
  tests/test_audit_s704_qccc_error_bound.py \
  -o addopts='' -v --junitxml=replay/review-tests.xml
```

Expected: 60 passing tests, no skips. The archived results are
45 and 15 passes in separate runs; this combined command is a
reproduction prescription, not a claim that it was executed here.

## 4. Reconstruct original proof at 96 and 160 bits

```bash
for bits in 96 160; do
  python scripts/verify_qcs01_qccc_ball_certificate.py \
    evidence/s653-qccc-dual-polish.json \
    --run-certification --acknowledge-high-memory-risk \
    --precision-bits "$bits" --rss-limit-mib 4096 \
    --wall-limit-seconds 1800 \
    --output "replay/original-${bits}.json"
done
```

Require the QCCC_EXCLUSION_CERTIFIED status, rigorous_certificate
true, all 36 sector checks, strictly positive exact margin,
optimizer_calls zero, and normal worker completion. The original
implementation performs a numerical provenance replay but not a new
optimization. Numerical proposals do not determine acceptance.

## 5. Reconstruct alternative proof

```bash
python scripts/verify_qcs01_qccc_reference_certificate.py \
  evidence/s653-qccc-dual-polish.json \
  --run-certification --acknowledge-high-memory-risk \
  --precision-bits 96 --order ABAB \
  --rss-limit-mib 4096 --wall-limit-seconds 1800 \
  --output replay/reference-smoke.json

python scripts/verify_qcs01_qccc_reference_certificate.py \
  evidence/s653-qccc-dual-polish.json \
  --run-certification --acknowledge-high-memory-risk \
  --precision-bits 96 --rss-limit-mib 4096 \
  --wall-limit-seconds 1800 \
  --output replay/reference-96.json
```

Require PARTIAL_REFERENCE_PSD_PASS for smoke and
QCCC_REFERENCE_EXCLUSION_CERTIFIED for the full run. The full run
must report 36 positive blocks, a positive margin, zero optimizer
calls and production_numeric_replay_executed false.
A partial run never proves the universal exclusion.
Platform-dependent congruence proposals may change positivity
endpoints or timing; require rigorous inequalities rather than
bitwise-identical replay output.

## 6. Reproduce component audits and rational error bound

```bash
python scripts/audit_s701_qccc_leaf_paths.py \
  --precision-bits 96 --output replay/leaf-paths.json

python scripts/audit_s702a_qccc_schur_basis.py \
  --precision-bits 96 --max-spins 10 \
  --output replay/schur.json

python scripts/audit_s702b_qccc_causal_coefficients.py \
  --precision-bits 96 --max-spins 10 \
  --output replay/causal.json

python scripts/audit_s702c_qccc_quantum_links.py \
  --precision-bits 96 --order ABAB \
  --output replay/links-smoke.json

python scripts/audit_s702c_qccc_quantum_links.py \
  --precision-bits 96 --output replay/links.json

python scripts/audit_s704_qccc_error_bound.py \
  --output replay/error-bound.json
```

The component audit runners above do not have the sampled resource
guard of the certificate runners. Run the smoke check before the
full link audit. Expected complete statuses:
QCCC_LEAF_PATH_AUDIT_PASS,
QCCC_SCHUR_BASIS_AUDIT_PASS,
QCCC_CAUSAL_COEFFICIENT_AUDIT_PASS,
QCCC_QUANTUM_LINK_AUDIT_PASS,
QCCC_OPERATIONAL_BOUND_AUDIT_PASS.
The last command verifies the pinned archived certificates, not
the newly replayed JSONs, and recomputes the rational norm bound.
It does not rerun interval reconstruction.

## 7. Independent review checklist

1. Verify the corrected positive-flow characterization (Wechs et al.
   Proposition 5), padding and the labelled-to-type quotient.
2. Verify simultaneous covariance for the full control-target
   interface, then the continuous-promise twirl for the operational
   error. Do not twirl a finite-only minimax objective.
3. Verify the spin phases, multiplicities, physical trace weight,
   unweighted coordinate adjoints and chronological Choi transposes.
4. Reconstruct the exact 60 rotations independently if possible;
   check the selected pair membership. No spanning theorem is
   required for the necessary-system exclusion.
5. Review the dual witness inequality and both PSD verification
   methods; reproduce all 36 blocks. Check that failures are
   inconclusive rather than interpreted as feasibility.
6. Review the exact Frobenius upper bounds and diamond factor of
   eight, and the adaptive sequential hybrid bound.
7. Check the literature for promise-specific results, indirect
   reductions, and new versions of recent preprints. The review
   date is 24 November 2026; no priority claim is made.
8. Review human authorship, AI disclosure, declarations and
   references before public dissemination.

The worker logs mentioned by the archived JSON reports are not
present in the evidence baseline. They can be regenerated by
the guarded commands; the original individual logs should be
preserved if available. The archived initial Schur test failure
and successful retry remain visible. A fresh full-suite run on
the final evidence baseline is not yet recorded.
