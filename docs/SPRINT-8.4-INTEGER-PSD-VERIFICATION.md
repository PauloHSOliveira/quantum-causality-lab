# S8.4a — Integer-only PSD acceptance gate

Status: implementation, pending local execution. Baseline
4ad2f35168383cc360c51ef9ebb11c90b2770da4.
The archived certificate and its sources remain unchanged.

## 1. Scope

Separate the construction of the 36 shifted Hermitian matrices from
the acceptance test for positive definiteness. The export bridge
reconstructs the same matrices at 96-bit ball precision using the
S7.3 reference path. It exports a portable dyadic enclosure of each
matrix. The standalone verifier needs only Python and NumPy, imports
no FLINT, and accepts using exact integer arithmetic. It does not
independently reconstruct the Schur, causal or switch coefficients,
or the RHS interval; those remain FLINT-dependent premises.
This is a third PSD acceptance path, not a third end-to-end
independent proof or external replication.

## 2. Portable enclosure

Let A be the exact shifted Hermitian matrix in a sector. Use grid
a=44. For each entry in the upper triangle, take outward lower
and upper endpoints of the real and imaginary components, then
floor/ceil their products by 2^a using integer shifts and division.
Choose integer midpoint components R,I and the sum of integer
component error bounds E. Fill the lower triangle by Hermitian
symmetry. The diagonal is exactly real because the mathematical
matrix was Hermitianized. The resulting integer arrays satisfy

    A = 2^(-a) (R + i I + D),
    |Re D_ij| + |Im D_ij| <= E_ij.

Each sector NPZ contains R, I and E as signed int64 arrays
(named real, imag, radius). The standalone gate validates dimensions,
Hermiticity of the midpoint and symmetry/nonnegativity of E.
The truth of the enclosure is a premise; hashes prove byte
consistency, not its mathematical correctness.

## 3. Integer proof of positivity

Let P=Pr+i Pi be a square Gaussian-integer matrix, proposed by
rounding a midpoint Cholesky inverse onto a u=36 bit grid.
The floating proposal is untrusted. Define Q=2^(-u) P,
N=2^(a+2u), and

    C0 = P^dagger (R+i I) P
    J = C0 - N I_n.

For a complex integer matrix define the row bound

    rho(M) = max_i sum_j (|Re M_ij| + |Im M_ij|).

For a nonnegative integer matrix E use its maximum row sum rho(E).
These quantities bound the corresponding complex induced infinity
norms. Since J is Hermitian, and A is exactly Hermitian,
submultiplicativity gives

    ||Q^dagger A Q - I_n||_op
      <= ||Q^dagger A Q - I_n||_infty
      <= [rho(J) + rho(P^dagger) rho(E) rho(P)] / N.

The first inequality uses Hermiticity (spectral radius at most the
induced infinity norm). Accept only if the integer numerator is
strictly smaller than N. Then Q^dagger A Q is positive definite,
Q has trivial kernel and is square, and A is positive definite.
No floating residual, Cholesky success, spectral estimate or
library error heuristic can satisfy the acceptance test alone.
A failed proposal or a too-wide enclosure is inconclusive.

The reported positive gap bounds the congruence, not the minimum
eigenvalue of the original matrix. The margin in the separating
inequality is checked separately by exact Fraction arithmetic.

## 4. Exact products without big-int BLAS

Decompose signed integers into signed base-2^26 digits; digit
magnitudes are <=2^26-1. An n-term dot product of two digit arrays
has every individual product and partial sum bounded in magnitude
by n*(2^26-1)^2. At the maximum dimension 360 this is below 2^63-1.
Consequently NumPy int64 matrix products cannot overflow in these
limb operations. Recombine with Python arbitrary-precision integers.
Complex products are implemented by three real integer products.
The exact Hermitian congruence is checked explicitly before applying
the row bound.

The trusted computation still includes Python and NumPy integer
semantics and correct implementation of the algebra. The method
does not claim formally verified machine code. A different
implementation of these integer operations is possible.

## 5. Reproduction

Activate the existing environment. Run the two test modules:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_s804_integer_psd.py tests/test_s804_enclosure_bridge.py -o addopts='' -v --junitxml=evidence/s804-integer-psd-tests.xml

Expected 21 tests. The standalone import test deliberately blocks
FLINT imports. The bridge fixtures require FLINT.

First run a one-order smoke test:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/export_s804_psd_enclosures.py --order ABAB --acknowledge-high-memory-risk --output evidence/s804-enclosures-smoke

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_s804_integer_psd.py evidence/s804-enclosures-smoke --output evidence/s804-integer-psd-smoke.json

Expected S804_PARTIAL_INTEGER_PSD_PASS, 6 positive sectors.
This is not a full certificate. Inspect any failure before running
all orders. The exporter has the shared sampled RSS/wall watchdog,
with default 4096 MiB / 1800 seconds; interruption terminates the
worker. The integer verifier processes one sector at a time and
bounds dimensions and archive sizes, but has no hard resource cap.
It prints each completed sector.

If the smoke test succeeds:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/export_s804_psd_enclosures.py --acknowledge-high-memory-risk --output evidence/s804-enclosures-full

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_s804_integer_psd.py evidence/s804-enclosures-full --output evidence/s804-integer-psd-full.json

Expected S804_CONDITIONAL_INTEGER_PSD_PASS, 36/36 sectors positive,
strictly positive separation margin, optimizer_calls=0. The
manifest binds the archived witness/report IDs and files. Keep
the portable NPZ inputs, manifest, worker log, monitor, reports
and test XML. These allow a reader to rerun the PSD arithmetic
without invoking the coefficient exporter.

Review archive size and privacy before staging evidence; do not
publish local identifiers or secrets. Preserve files without
overwriting any previous attempts. Use git add -f only for
the specific export worker logs (the repository ignores *.log).
The full input package may be larger than earlier JSON evidence.

## 6. Remaining work

S8.4a reduces FLINT dependence only at the positivity gate. The
next decision is whether to implement an independent interval
coefficient reconstruction (S8.4b) or proceed to manuscript review
with the remaining shared dependency clearly stated. Neither an
external replication nor scientific novelty is established by
this sprint. No new full run or tests have been executed by the
authoring environment.
