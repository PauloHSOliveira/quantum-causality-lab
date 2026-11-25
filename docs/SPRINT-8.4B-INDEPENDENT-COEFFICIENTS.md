# S8.4b — Independent integer coefficient reconstruction

Status: experimental implementation; tests and all reconstruction
runs pending. Stacked on PR #31 (S8.4a) because its exact integer
product and PSD gate are reused. The historical proof and witness
are unchanged. The S8.4a evidence commit may be merged separately;
retarget this branch afterwards.

## Scope and proof arithmetic

No FLINT is imported. The runner explicitly rejects imports of that
package. Shared premises are the analytic tree reduction, conventions,
exact Q(sqrt(5)) rotation inventory and archived binary64 dual witness.
This is alternative arithmetic, not an independent theorem or
external replication.

Use S=2^80. Every complex array has integer midpoint R+iI and
uniform nonnegative integer error e, enclosing each exact entry
within complex L1 error e/S. Rational inputs use floor division.
Square roots of nonnegative rational p/q use
floor(sqrt(floor(p*S*S/q))) computed by integer isqrt.
The next grid point is a strict upper bound unless the square is
exact. All binary64 witness entries are interpreted as exact
dyadics before outward conversion and Hermitian projection.

For products, let M,N be max-entry L1 midpoint magnitudes in
integer units and e,f the two error bounds. Each unrounded
complex product has error at most M*f+N*e+e*f. For an inner
dimension k, the sum has error at most k times this quantity.
Divide by S, round the bound upward and add two grid units for
the floor of each midpoint component. Entrywise and Kronecker
products use k=1. Additions, transpose, conjugation, reindexing,
sums and rational scaling preserve the stated enclosure
invariant by the triangle inequality and outward rounding.
Integer matrix products use the overflow-bounded limb
implementation of S8.4a.

The channel Choi is computed directly as vec(U)vec(U)^dagger/2
+ I/4. U comes from the exact quaternion lift, with sqrt(5)
enclosed by integer arithmetic. Switch Choi entries use the
bilinear intermediate-index contraction. No Kraus or FLINT
coefficient routine is imported.

Clebsch–Gordan path amplitudes are signed square roots of
products of positive rationals, formed recursively in the
computational basis. Each leaf row corresponds to a unique
up/down branch. The phase is checked by the singlet fixture.
The physical epsilon factors act on even chronological target
axes. Trace adjoints use the proven exact dimension ratio
(j+1)/(p+1) with doubled spin labels, and identity adjoints
use weight one, with cross-parent terms zero. The causal
recurrence is the prefix-eliminated chain from S6.6.
Quantum link adjoints explicitly sum all magnetic columns and
contract the external control/target indices.

Compute the RHS upper bound and separation margin independently,
then subtract the historical exact shift from each Hermitian
sector. Export outward from grid 80 to grid 44. The S8.4a
integer congruence gate proves positivity from those enclosures.
The Cholesky proposal is not trusted. Strict positivity of all
36 sectors and positive separation are required for EXCLUDED.
A partial scope, timeout, or failed bound is not a certificate.

## Operator gates

Activate the existing environment and run the new unit tests:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_s804b_dyadic_coefficients.py -o addopts='' -v --junitxml=evidence/s804b-dyadic-tests.xml

Expected 16 tests. Then run the smallest ABAB sector (physical
spin 5, doubled spin 10, dimension 4):

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_s804b_independent_certificate.py --order ABAB --twice-spin 10 --acknowledge-high-memory-risk --output evidence/s804b-smoke-spin10

Expected S804B_PARTIAL_PASS, 1/1 positive sector, no FLINT.
The RHS margin must be >999/1000000 even on the smoke run.
This checks the global scalar RHS, one sector and the relevant
coefficient chain; it does not prove the other sectors.

If successful, run ABAB with doubled spins 8 and 6 first:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_s804b_independent_certificate.py --order ABAB --twice-spin 8 --twice-spin 6 --acknowledge-high-memory-risk --output evidence/s804b-smoke-spin8-6

Report wall time and RSS before attempting dimension 360. The
new fixed-grid matrix multiplications may be much slower than
FLINT. No measured throughput is available yet. Full runs are
supported by omitting the scope flags, but do not start a
full run before evaluating the larger-sector smoke results.
A 4096 MiB sampled RSS watchdog and 1800-second wall limit
are defaults; neither constitutes a hard OS memory cap.
The worker log reports stages, and the parent terminates and
joins the process group on interruption. Never overwrite an
attempt; use a new output path.

## Remaining acceptance gates

Review numerical output and exact error bounds for all required
sectors, compare independent enclosure inputs against S8.4a
where available, and validate the complete sector inventory and
provenance. Preserve NPZ files, worker logs, monitor, result JSON
and JUnit XML. No end-to-end result is established until the
full 36-sector run passes. No novelty or external review claim.
