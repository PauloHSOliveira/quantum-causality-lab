# Sprint 4.25 — Rigorous candidate verification with ball arithmetic

## Recorded S4.24 evidence

ABAB, eta=lambda=1/2, eight selected orbit representatives, 6000 inner steps:
raw numerical margin 0.02700562743218643, normalized estimate
0.06869627236660876, numerical replay passed. The original AL witness NPZ
SHA-256 is b4befe515aed6b1edfbb836b72f03e88de9079b8ecfc9bd0fbb4930f272ef4b0.
This is a candidate, not a certificate.

## Verification strategy

For the fixed-order reduced comb blocks, X_j PSD, weighted trace 64, and
all causal equations plus the eight exact switch equalities M X=b, a dual
direction y proves impossibility if H_j=(M* y)_j is at least
t(2j+1)I for every j and 64t-<y,b> > 0. We reconstruct the coefficients
independently in Arb complex ball arithmetic, treating the archived binary64
multipliers as exact dyadic numbers and symmetrizing exactly. Switch weights
are exactly 1/sqrt(8); causal stage weights are one. No rounding assumption
on BLAS or approximate eigensolvers is used for the proof.

- Exact Q(sqrt(5)) quaternion lifts; noisy Choi as half unitary Choi plus I/4.
- Independent bilinear switch target contraction; physical slots A,B,A,B.
- CG path coefficients built from rational square roots; signed epsilon
  pseudoreality permutation; interval Gram contractions and causal adjoint
  using exact rational irrep ratios.
- Propose a common dyadic shift t using ordinary eigensolvers. Verify each
  shifted Hermitian sector by an interval congruence U†(H_j-t d_j I)U,
  where U is a square matrix of exact dyadic approximate eigenvectors.
  Strict positive diagonal dominance proves positivity (Gershgorin) and
  implies U nonsingular. Reject uncertainty; the float eigensolver proposes
  but never certifies.
- Compare outward-rounded Arb lower endpoint of the raw margin against
  zero. Record dyadic endpoints for shift, RHS upper bound and margin lower
  bound. The exact mathematical decision depends only on Arb comparisons.
- Re-execution reads original JSON+NPZ, validates provenance and old numeric
  replay, then recomputes the proof; no optimizer. The source report and
  witness are hash-bound. Certificate JSON is a result, not standalone proof.

The eight-pair necessary relaxation suffices for exclusion of universal ABAB.
Neither exact A5 basis completeness nor convergence of the AL solver is
needed for this implication. The analytic SU(2) twirling/Schur and causal
map derivations remain mathematical dependencies; this is not a formal proof
assistant proof. No conclusions for AABB, ABBA, BAAB, BABA, BBAA, MIX or
QC-CC. QCS-01 stays UNKNOWN even on successful ABAB exclusion.

## Running on Mac

Install python-flint in the existing virtual environment:
    python -m pip install 'python-flint>=0.8,<1'

Run regression tests before any certificate attempt. These compare interval
midpoints with prior numerical operators for small link fixtures and all
causal sizes; they also reject indefinite and uncertain matrices. The full
four-slot reconstruction and its memory/time cost are unmeasured at
publication; the new suite has not been executed here.

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_ball_certificate.py -o addopts='' -q
    OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_fo4_ball_certificate.py evidence/s424-abab-al-intensive.json --output evidence/s425-abab-preflight.json
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_qcs01_fo4_ball_certificate.py evidence/s424-abab-al-intensive.json --run-certification --acknowledge-high-memory-risk --precision-bits 96 --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s425-abab-certificate.json

Progress is written in the worker log. The watchdog samples RSS, not a hard
memory limit. A timeout, missing dependency, worker failure or inconclusive
interval is NOT evidence of feasibility or infeasibility. Preserve original
S4.24 JSON and NPZ alongside the result. Do not repeat optimization.
