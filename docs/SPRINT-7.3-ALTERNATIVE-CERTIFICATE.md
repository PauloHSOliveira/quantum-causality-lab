# S7.3 — Alternative interval certification

The operator reports both S7.2c smoke and full audit PASS at 96 bits,
including 288 pair-sector comparisons and 12,899,328 complex link
entries. All comparisons use the archived switch multipliers.
This stage attempts a second certificate for the same mathematical
witness, without invoking the production numerical replay or optimizer.

## Reconstruction

Interpret every archived binary64 multiplier as an exact dyadic,
then take its Hermitian part algebraically. Use the fixed eight
channel pairs and the same archived shift t=-294628837633219/2^55.
Reconstruct the causal adjoint along each terminal history using
S7.2b overlap-derived trace and identity adjoints. Let T_n denote
partial trace of the last target spin and I_n denote insertion of
identity on that spin (both mapping between n-1 and n spins in
the appropriate direction). For a leaf h of length four, set

    G_1 = T_2* z_empty - I_3* z_h[:1]
    G_k = T_(2k)* z_h[:k-1] - I_(2k+1)* z_h[:k]
          + (1/2) T_(2k)* T_(2k-1)* G_(k-1)
    H_causal,h = T_final* (z_h + (1/2) T_9* G_4).

Here T_final traces the last target spin and last control, and
adjoints use unweighted coordinate pairings. This is the leaf-chain
identity reviewed in S7.1, now evaluated with alternative coefficients.
The root RHS pairing is counted once globally, not once per leaf.

Reconstruct the channel Choi matrices and coherent switch targets
through the S7.2c Kraus formulas. Use the S7.2a ladder basis and
S7.2c physical contraction for every link. Sum the causal adjoint and
eight link adjoints per block. The original exact quaternion inventory
and FLINT arithmetic remain shared trust dependencies. The production
proof's causal adjoint, link contraction and PSD gate are not called.

## Positivity gate

For each Hermitian block H in doubled spin j, form
A=H-t(j+1)I. A floating midpoint Cholesky factor L proposes the square
matrix U=(L^dagger)^(-1). Treat U as exact dyadic entries; compute
C=U^dagger A U using interval arithmetic. Bound the squared Frobenius
norm of C-I by summing squared interval absolute upper endpoints.
Accept only if that sum has a rigorous upper bound strictly below 1.

Indeed ||C-I||_op <= ||C-I||_F < 1 implies C is positive definite.
Because U is square this also implies U has full rank, hence A is
positive definite. A failed floating proposal can only cause the
gate to fail, not justify accepting a nonpositive block. No floating
eigenvalue or factorization accuracy is accepted as proof.

For a full certificate require all 36 sector checks and a strictly
positive lower endpoint of 64t-beta, with beta including the root
and eight switch RHS pairings. Partial order runs can never certify
QC-CC exclusion. Any failed positivity gate or worker failure is
inconclusive, not evidence for feasibility.

## Execution and evidence

The guarded worker binds the archived report/witness hashes and
previous audit source hashes. It shares the existing sampled memory
and wall watchdog and records a worker log. Use one order as a
resource and positivity smoke test before the full run. The 4096
MiB watchdog is not a hard operating-system RSS cap.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_reference_certificate.py -o addopts='' -v --junitxml=evidence/s703-qccc-reference-tests.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_qcs01_qccc_reference_certificate.py evidence/s653-qccc-dual-polish.json --run-certification --acknowledge-high-memory-risk --precision-bits 96 --order ABAB --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s703-qccc-reference-smoke.json

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_qcs01_qccc_reference_certificate.py evidence/s653-qccc-dual-polish.json --run-certification --acknowledge-high-memory-risk --precision-bits 96 --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s703-qccc-reference-certificate-96bit.json

Expected 11 passing tests, PARTIAL_REFERENCE_PSD_PASS for smoke and
QCCC_REFERENCE_EXCLUSION_CERTIFIED for a successful full run.
These are targets, not obtained results. All S7.3 execution is pending.
Earlier S7.2a retry and S7.2b/S7.2c test XML should also be archived;
their audit results alone do not establish those test counts.
No historical certificate source is modified. Even a successful
alternative certificate is a reproduction of the same witness,
not an independent external review or a novelty assessment.
