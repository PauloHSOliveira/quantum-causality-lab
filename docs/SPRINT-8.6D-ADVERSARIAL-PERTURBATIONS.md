# S8.6d — Adversarial perturbations

Baseline: 85137e153a938d70ad891aefebad463348d85991.
S8.6c is a separate branch; this experiment depends only on S8.4b and S8.6b.

## Question

Can the archived exact positivity gate be replayed successfully after explicit
Hermitian complex perturbations of every assembled shifted dual block, within
the certified joint perturbation budget? Can it reject clearly invalid inputs?

Let mu be the certified S8.6b weighted spectral lower bound and Delta the
archived separation lower bound. For each block of weight w=2j+1, apply an exact
grid-44 Hermitian matrix D with row-sum norm bound rho(D)<=w alpha.
The direction has a negative diagonal and disjoint complex off-diagonal pairs.
The actual norm bound is calculated in Python integers; conversion to int64
is checked for overflow. The radius of each enclosure is unchanged because
the perturbation is exactly dyadic. All archive files are read-only.

Two predefined scenarios:

1. Fixed shift: alpha=mu/2, downward shift s=0, synthetic RHS increase b=Delta/2.
2. Adjusted shift: alpha=mu+Delta/128, s is the ceiling of
   alpha-mu+mu/4 on the grid 2^-44, and b=Delta/4.

For either scenario the new shifted block is A+D+s w I. The analytic weighted
slack is at least mu-alpha+s>0. The retained margin is Delta-64s-b>0.
The extra mu/4 in the second scenario avoids the semidefinite boundary.
Each of 36 blocks is independently checked in each scenario (72 strict
positivity gates), with fresh untrusted numerical preconditioners. The
arithmetic test, not Cholesky, determines acceptance.

For an arbitrary Hermitian entry perturbation satisfying
|Re D_ij|+|Im D_ij|<=delta, rho(D)<=n delta. The maximum n/w over the
six block dimensions is 168. Hence a sufficient uniform entrywise
condition at fixed shift is delta<=mu/168, provided b<Delta.
This is a bound in assembled block coordinates, not raw link or channel
coefficients. The experiment selects one deterministic perturbation
direction per block and scenario, not every possible direction.

## Negative controls

On an archived dimension-four block, explicitly supply a singular
preconditioner, replace a diagonal entry by one whose exact enclosure
upper bound is -1, and submit a non-Hermitian midpoint.
The first two must not pass the exact positivity gate and the last must
raise an input validation error. An inconclusive general PSD test is not
proof of nonpositivity; here the negative diagonal is a separate direct proof.

## Execution

From the repository root, with the recorded environment activated:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    python -m pytest tests/test_s806d_adversarial_perturbations.py -o addopts='' -v --junitxml=evidence/s806d-tests.xml
    python scripts/audit_s806d_adversarial_perturbations.py --output evidence/s806d-adversarial-perturbations.json

Expected: nine passing tests, S806D_CONDITIONAL_PERTURBATION_AUDIT_PASS,
72 positive checks, all three negative controls rejected, and strictly
positive exact retained margins. No runtime measurement yet. The runner
processes one sector at a time and has no separate RSS watchdog; run serially.

## Scope

This is a controlled stress test of assembled matrix enclosures and scalar
separation bookkeeping. The RHS increase is synthetic, not reconstructed from
a physical channel perturbation. No new feasibility decision for a physical
promise is made. It does not replay coefficient reconstruction, establish
correctness of every shared convention, prove protection against arbitrary
systematic errors, optimize the witness, or constitute independent replication.
The exact analytic budget is general within its stated norms, but the
experimental checks sample only the specified perturbation directions.
