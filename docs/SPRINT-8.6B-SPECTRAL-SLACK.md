# S8.6b — Original-coordinate spectral slack

Status: implementation and derivation ready for local execution.
The S8.4b proof path and witness are unchanged.

## Review correction

The reviewer compares the dimensionless congruence residual with
the operational half-diamond lower bound. They are not comparable
error budgets. The congruence residual is tested against one; the
operational error is derived from a distinct scalar separation.
Rounding errors already included in the enclosure cannot separately
consume the certified margin. No numerical slack protects against
arbitrary unmodelled conceptual mistakes.

For square Q, strict positive definiteness of Q* A Q implies Q is
invertible: if Qv=0 for a nonzero v, then the congruence quadratic
form vanishes at v. A singular proposal therefore cannot pass a
sound strict congruence gate. Nor does an arbitrary consistent
matrix norm necessarily dominate the spectral norm: here Hermiticity
and the induced row-sum bound are the relevant facts.

## Original-coordinate eigenvalue lower bound

For each shifted block A = H - t w I, w=2j+1, let the exact integer
gate establish ||Q* A Q - I||_op <= u < 1. Then Q* A Q >= (1-u)I.
For any x put v=Q^-1 x. Since ||x|| <= ||Q||_op ||v||,

    x* A x >= (1-u)||v||^2 >= (1-u)||x||^2 / ||Q||_op^2.

Use Q=P/2^36, with the exact Gaussian-integer proposal P. With rho
the integer complex L1 row-sum bound of S8.4a, the standard spectral
norm estimate ||Q||_op^2 <= ||Q||_1 ||Q||_infty gives the exact
rational upper bound

    q2 = rho(P) rho(P*) / 2^72.

Both row and column factors are needed. Hence

    lambda_min(A) >= (1-u)/q2 = ell > 0.

Let mu = min_(h,j) ell_(h,j)/(2j+1). Then all dual blocks obey
H_(h,j) >= (t+mu)(2j+1)I. This is an original-coordinate reduced
matrix bound, not the unweighted congruence gap. The runner obtains
new untrusted preconditioner proposals, replays the exact PSD gate
on all archived enclosures and computes these rational quantities.
It checks the pinned Git blob of the S8.4b result, source SHA-256s,
all 36 NPZ sizes/hashes and inventory. It does not reconstruct
coefficients or replay the RHS; those remain archived premises.

## Perturbation lemma

Suppose a Hermitian perturbation changes the dual blocks by D_hj
with ||D_hj||_op <= alpha (2j+1), and changes the scalar RHS beta
of the separation inequality by at most b upwards. Here alpha,b
are nonnegative, in their own dual-coordinate units. Then

    H_hj + D_hj >= (t+mu-alpha)(2j+1)I.

Keeping shift t is valid for alpha <= mu. With a possibly reduced
shift t' = t - max(0,alpha-mu), all blocks still satisfy the
required PSD inequality. The physical trace remains 64, so the
perturbed separation is bounded below by

    Delta - 64 max(0,alpha-mu) - b.

Strict positivity suffices for exclusion of the perturbed necessary
system, provided its PSD variables, weighted trace and dual pairing
remain of the stated form. An explicit conservative joint rectangle
is alpha <= mu/2, b <= Delta/2; the retained separation is at least
Delta/2. Equality at a PSD boundary is allowed for dual separation,
but the numerical replay itself demands strict original positivity.

These are bounds on perturbations of assembled dual blocks and
scalar RHS. They do not certify arbitrary errors in phases,
indexing, model assumptions, raw channel parameters, or physical
noise. Mapping a specified coefficient error to alpha and b would
require a separate bound on the corresponding contractions and
multipliers. This lemma is homogeneous in the witness scale and
does not claim optimal perturbation tolerance.

## Local execution

From the repository root with the recorded environment active:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -m pytest tests/test_s806_reduction_slack.py -o addopts='' -v --junitxml=evidence/s806-ab-tests.xml
    python scripts/audit_s806a_type_quotient.py --output evidence/s806a-type-quotient.json
    python scripts/audit_s806b_spectral_slack.py --output evidence/s806b-spectral-slack.json

Expect 18 tests, S806A_TOPOLOGY_AUDIT_PASS, and
S806B_CONDITIONAL_SPECTRAL_SLACK_PASS with all 36 sectors and
positive exact weighted spectral lower bound. The new runner
uses the existing dimension-360 bounded limb gate and reads one
NPZ at a time. It has no separate RSS watchdog; run serially in
the local environment, not concurrently with other certificates.
No measured runtime is claimed.

Preserve results and test XML. Do not mark the new experiments
passed until executed and audited. The analytic source audit,
finite topology enumeration and spectral replay do not constitute
external review or a new coefficient reconstruction.

## Remaining S8.6 work

S8.6c: investigate indirect prior-art reductions.
S8.6d: controlled coefficient-level adversarial tests where useful.
S8.6e: incorporate corrections and actual evidence in manuscript v0.3.
