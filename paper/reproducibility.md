# Reproducibility supplement

Companion to [manuscript.md](manuscript.md), v0.3. Sections 1–11 preserve the historical v0.2 reproduction commands and their pinned baselines; Section 12 adds the v0.3 evidence baseline.

## 1. Historical evidence baseline (v0.2)

The original evidence baseline is commit
`d8ae8a0869aa841c13480f67aa4199b2df53c64c`. The revised baseline is
`1c6d81d248c8fa3af8759ecf5bda4baf01406cdc` of
https://github.com/PauloHSOliveira/quantum-causality-lab.
The v0.2 revision changes documentation and adds a final-suite evidence audit. The final suite was executed on commit `5a8a4ba14f69bd7f173ce92235fd3d539731441e`; its evidence is archived in `evidence/s805-final-suite/`. Verification does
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
reports python-flint 0.9.0. The original historical environment was not recovered. The fresh
S8.1 reproduction environment is recorded under
`evidence/s801-reproduction-mac-recovered/`, including installed
distribution versions, requirements, numeric library configuration,
environment metadata and pip checks. Python 3.12.16, arm64 Darwin,
NumPy 2.5.5 and python-flint 0.9.0 were recorded. These are version
pins, not a hash-locked wheel archive or a historical snapshot.
The S8.4b no-FLINT path can also run in a minimal environment.

```bash
git clone https://github.com/PauloHSOliveira/quantum-causality-lab.git
cd quantum-causality-lab
git checkout 1c6d81d248c8fa3af8759ecf5bda4baf01406cdc

python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r evidence/s801-reproduction-mac-recovered/requirements-reproduction.txt
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
python -m pip freeze > /tmp/qcl-reproduction-pip-freeze.txt

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
export PYTHONPATH="$PWD/src"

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

## 7. S8.1 reproduction archive

Run the package consistency check from the revised baseline:

```bash
python scripts/run_s801_reproduction.py --verify-only \
  evidence/s801-reproduction-mac-recovered
```

Require S801_REPRODUCTION_PASS, 108 positive sector checks, zero
optimizer calls, and the exact original operational bound. This
checks recorded results, manifests and recovery metadata; it does
not rerun matrix reconstruction. The fresh full suite was executed
at 68b41692ac87fb0687886591d604c07ef1eef4a6, with 939 collected,
936 passed, 3 historical skips and no failures/errors. At
4e57c808003494ad9b31bf63055d13eecef34156 the recovered run reused
the validated original-stage evidence and executed 15 recovery tests,
recaptured environment metadata and reran reference-96.
The archive contains the prior manifest and summary, the single
recorded changed reference worker log, and the final file manifest.
The S8.1 runner's fresh-run baseline guard predates S8.2–8.4;
use the historical reproduction commit for a fresh S8.1 run,
not an arbitrary later checkout. The separate commands in this
supplement can be used at the revised baseline.

## 8. Strengthened analytic bounds and pair sensitivity

The S8.2 audit and S8.3 selection/sensitivity reports are
`evidence/s802-strengthened-bounds.json`,
`evidence/s803-pair-selection.json`, and
`evidence/s803-frozen-dual-sensitivity.json`. The S8.3 worker log
and each stage's test XML are archived.

```bash
python scripts/audit_s802_strengthened_bounds.py \
  --output replay/s802-strengthened-bounds.json
python scripts/audit_s803_pair_selection.py \
  --output replay/s803-pair-selection.json
python scripts/run_s803_pair_sensitivity.py \
  --mode full --precision-bits 96 \
  --rss-limit-mib 4096 --wall-limit-seconds 1800 \
  --acknowledge-high-memory-risk \
  --output replay/s803-frozen-dual-sensitivity.json
```

Require S802_STRENGTHENED_BOUND_AUDIT_PASS,
S803_PAIR_SELECTION_AUDIT_PASS and S803_FROZEN_DUAL_SENSITIVITY_PASS.
The last status only requires a passing all-eight baseline and
classification of the declared cases. The ten proper subsets were
inconclusive in the archived run; a different proposal may change
a later outcome. Neither minimum pair count nor optimum error is
determined.

## 9. Alternative arithmetic

S8.4a input enclosures and manifests are in
`evidence/s804-enclosures-smoke/` and
`evidence/s804-enclosures-full/`. The complete report is
`evidence/s804-integer-psd-full.json`. Its standalone gate can
be replayed without FLINT:

```bash
python scripts/verify_s804_integer_psd.py \
  evidence/s804-enclosures-full \
  --output replay/s804-integer-psd-full.json
```

Require S804_CONDITIONAL_INTEGER_PSD_PASS, 36/36 sectors and
psd_gate_uses_flint false. The input enclosures remain
FLINT-dependent premises. To rebuild the input enclosures:

```bash
python scripts/export_s804_psd_enclosures.py \
  --acknowledge-high-memory-risk \
  --output replay/s804-enclosures-full
```

S8.4b reconstructs all coefficients and the separation RHS without
FLINT. Its exact result, input arrays, worker log and monitor
are in `evidence/s804b-full-certificate/`. A minimal separate
POSIX environment (not a historical freeze) can be made with
Python 3.12 and the recorded package versions:

```bash
python3.12 -m venv /tmp/qcl-integer-venv
source /tmp/qcl-integer-venv/bin/activate
python -m pip install 'numpy==2.5.5' 'psutil==7.2.2' 'pytest==9.2.0'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/src" PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
python -m pytest tests/test_s804_integer_psd.py \
  tests/test_s804b_dyadic_coefficients.py -o addopts='' -v
python scripts/run_s804b_independent_certificate.py \
  --order ABAB --twice-spin 10 --acknowledge-high-memory-risk \
  --output replay/s804b-smoke-spin10
python scripts/run_s804b_independent_certificate.py \
  --rss-limit-mib 4096 --wall-limit-seconds 1800 \
  --acknowledge-high-memory-risk \
  --output replay/s804b-full-certificate
```

The minimal test prescription collects 32 tests (16 integer PSD
tests and 16 dyadic coefficient tests), excluding the five bridge
fixtures requiring FLINT. It has not been executed as a combined
minimal-environment run. The runner blocks FLINT imports even when
installed. The complete archived run took 888.676 seconds and
274.719 MiB peak sampled worker RSS; those are measurements, not a
runtime guarantee. The final status must be
S804B_INDEPENDENT_ARITHMETIC_CERTIFIED, with all 36 positive
sectors, a positive exact margin, zero optimizer calls and both
coefficient_reconstruction_uses_flint and psd_gate_uses_flint false.
A partial run cannot establish full exclusion.

The integer path shares the analytic reductions, exact rotation
source, witness and Python/NumPy semantics. It does not use
FLINT coefficients or exported S8.4a arrays as premises. It is
not an independent external replication or machine-checked
proof. Reproduction compares exact validity conditions; a different
numerical proposal may produce different congruence bounds.

## 10. Final baseline regression gate

The S8.1 full suite predates S8.2–S8.4b. To reproduce the completed v0.2 regression gate, checkout the recorded execution commit `5a8a4ba14f69bd7f173ce92235fd3d539731441e` in a separate clean worktree and run the full suite in the complete recorded environment (not the
minimal no-FLINT environment):

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH="$PWD/src"
mkdir -p evidence/s805-final-suite
git rev-parse HEAD > evidence/s805-final-suite/execution-commit.txt
python -m pip list --format=json > evidence/s805-final-suite/packages.json
python -m pip check > evidence/s805-final-suite/pip-check.txt
python -m pytest tests -o addopts='' -v \
  --junitxml=evidence/s805-final-suite/tests.xml \
  > evidence/s805-final-suite/tests.log 2>&1
python scripts/audit_s805_final_suite.py evidence/s805-final-suite \
  --output evidence/s805-final-suite/audit.json
```

Require S805_FINAL_SUITE_AUDIT_PASS, zero failures/errors and no unexpected skips. The audit compares testcase identities against all archived S8 regression reports, checks source consistency and records evidence hashes. It does not replay the tests.
Preserve output, including failures, and use a new directory
for a retry. The archived S805_FINAL_SUITE_AUDIT_PASS records 1,007 collected and required identities, 1,004 passed, three historical optional-backend skips, zero failures/errors, and 164.05 s elapsed. Three CVXPY warnings are preserved in the log. The audit binds five evidence files by SHA-256 and six historical JUnit archives; it verifies recorded results rather than independently executing them. A fresh run must be evaluated on its own evidence.

## 11. Independent review checklist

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
5. Review the dual witness inequality and the ball and integer PSD
   methods; reproduce all 36 blocks. Check that failures are
   inconclusive rather than interpreted as feasibility.
6. Review the exact Frobenius upper bounds and diamond factor of
   eight, and the adaptive type-count hybrid and constructive approximation bound.
7. Check the literature for promise-specific results, indirect
   reductions, and new versions of recent preprints. The review
   date is 25 November 2026; no priority claim is made.
8. Review human authorship, AI disclosure, declarations and
   references before public dissemination.

The original Phase 6/7 individual worker logs remain unavailable in
the original baseline. Fresh S8.1 and S8.3/S8.4 logs are archived
and the new timing table refers to the fresh executions. The initial
Schur test failure and successful retry remain visible. The final revised-baseline full-suite run passed the S8.5 regression audit.
External replication, formal verification and novelty review
remain open.

## 12. Second-review evidence (v0.3)

The integrated S8.6a–d baseline is
`b870f629668e735b94ff6abafd97b4e579fd0e7a` .
The four stages add only audits, tests, documentation and evidence.
The historical witness, coefficient reconstruction and integer PSD gate
are unchanged. The v0.2 full-suite report remains an execution at its
recorded commit. A separate integrated S8.6e suite has now been archived for v0.3.

| Evidence file (under evidence/) | Git blob |
|---|---|
| s806-ab-tests.xml | 830bbcbeabeca511aeb3b004b8c4cb5f69140f5a |
| s806a-type-quotient.json | 12896fbfe6ae696ee865396f7c86f06c01644e87 |
| s806b-spectral-slack.json | a14fe9d6cb5af929cb2912888193e2c8ad38cd82 |
| s806c-tests.xml | 01164d0650783fbc6d1f4818bdcdee37aea2f54f |
| s806c-promise-kernel.json | 5d407ec11e1120b9b1fb2d16d17779b4cb30633d |
| s806d-tests.xml | 3d3ded7bc5d12960ddac2daa55a7c348edbc6693 |
| s806d-adversarial-perturbations.json | 0058797e7e95d28d0d633aed4a5182316cba4d3d |
| s806e-final-tests.xml | 35ca46189fad920bdf6b63f1dcaed1ec1756fb89 |

Source documents:
[necessity and quotient](../docs/SPRINT-8.6A-QCCC-NECESSITY.md),
[spectral slack](../docs/SPRINT-8.6B-SPECTRAL-SLACK.md),
[prior-art reductions](../docs/SPRINT-8.6C-PRIOR-ART-REDUCTIONS.md),
[adversarial perturbations](../docs/SPRINT-8.6D-ADVERSARIAL-PERTURBATIONS.md).

In a clean worktree at the integrated baseline, activate the complete
recorded environment from Section 2. Use fresh replay filenames.

```bash
git checkout b870f629668e735b94ff6abafd97b4e579fd0e7a
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH="$PWD/src"
mkdir -p replay
python -m pytest tests/test_s806_reduction_slack.py \
  tests/test_s806c_promise_kernel.py \
  tests/test_s806d_adversarial_perturbations.py \
  -o addopts='' -v --junitxml=replay/s806-targeted-tests.xml
python scripts/audit_s806a_type_quotient.py --output replay/s806a-type-quotient.json
python scripts/audit_s806b_spectral_slack.py --output replay/s806b-spectral-slack.json
python scripts/audit_s806c_promise_kernel.py --output replay/s806c-promise-kernel.json
python scripts/audit_s806d_adversarial_perturbations.py --output replay/s806d-adversarial-perturbations.json
```

The three separate archived targeted runs passed 18, 6 and 9 tests,
respectively (33 additional tests, no failures or skips). The combined
targeted command above has not itself been executed in the archived runs.
The separate S8.6e full suite collected 1040 tests, with 1037 passes,
three historical optional-backend skips, zero failures and errors.
The XML records 170.644 s (170.65 s in the supplied console summary).
The console log reports the same three CVXPY warnings as v0.2.
The uploaded XML contains exactly the union of the 1007 historical
identities and 33 new identities, with matching outcomes and no duplicates.
The evidence commit b690e5c144bafd7dbf821b65f52123be1a6a30c7 differs
from the preceding manuscript branch head 3dfbe2d2b4a43690c9810bcc5cca06a1bbe7b1e7
only by the new XML. The supplied console transcript reports checkout
of that manuscript branch and Python 3.12.16, pytest 9.2.0 on Darwin;
a new package inventory and independently recorded execution SHA were
not collected. The remote audit checked archived identities, outcomes
and repository trees, not execution of the tests. To reproduce, use a
clean worktree at the preceding manuscript head and the recorded environment,
then run `python -m pytest tests -o addopts='' -v --junitxml=replay/s806e-final-tests.xml`
with the environment variables above. Preserve fresh results separately.

Expected audit conditions:

- S806A_TOPOLOGY_AUDIT_PASS: 65 labelled nodes, 19 type nodes,
  64 edges, 18 canonical edges, 46 zero edges, trace 64.
- S806B_CONDITIONAL_SPECTRAL_SLACK_PASS: 36 positive blocks,
  strictly positive exact global weighted spectral lower bound.
  The archived minimum is
  3322974860722529146439829928390649/8777029500849526996097864511505249075200.
- S806C_EXACT_KERNEL_AUDIT_PASS: single rank 35 and kernel 20,
  pair rank 1225 and kernel 1800, physical probability gap 3/32.
- S806D_CONDITIONAL_PERTURBATION_AUDIT_PASS: 72 positive checks,
  three rejected invalid controls, positive retained separation in
  both scenarios. The fixed and adjusted margin lower bounds are
  1208925819614404382455/2417851639229258349412352 and
  1179633131711467662565/4835703278458516698824704.

S8.6b and S8.6d use archived S8.4b enclosures; the S8.6d experiment
also pins the archived S8.6b result, not the new replay output.
Different preconditioner proposals may give different residual bounds
in fresh runs. Both runs process one sector at a time; unlike the
earlier reconstruction runners, they have no separate RSS watchdog.
Run them serially. No coefficient reconstruction is replayed by these
two audits. The perturbations are assembled-block perturbations, with a
synthetic scalar RHS increase, not a physical oracle noise experiment.
The S8.6a finite check does not prove the CP instrument semantics,
and the S8.6c symbolic rank check is not a proof of the encoding lemma.
No external replication, machine-checked full theorem or priority
claim follows from these artifacts.

## 13. Planned formal verification

See [the Lean 4 roadmap](../docs/LEAN4-FORMALIZATION-ROADMAP.md).
This is a proposed future proof project, not an additional validated
certificate. No Lean theorem, build, or verification run is claimed
for v0.3. The existing Python proof and evidence remain the basis
of the reported result.
