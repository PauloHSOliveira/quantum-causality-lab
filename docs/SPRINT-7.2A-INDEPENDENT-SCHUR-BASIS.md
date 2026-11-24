# S7.2a — Alternative Schur-basis generation

S7.1 operator reports six passing tests and an interval comparison
of all 36 adaptive causal sectors (1,612,416 complex entries) at 96
bits. That comparison shares the existing basis and trace primitives.

This stage isolates the basis construction. It generates the coupling
paths without the production enumeration. For a parent highest-weight
vector v with doubled spin p, the highest vector of the higher-spin
branch is v tensor up. For p>0 the lower-spin branch is

    sqrt(p/(p+1)) [(J_- v)/p tensor up - v tensor down].

Indeed J_+ annihilates v, and J_+ J_- v=p v. The two terms are
orthogonal and the indicated normalization is exact. The negative parent-high/down coefficient fixes the archived phase. Each remaining weight is obtained
by applying total J_- and dividing by sqrt((j+m)(j-m+1)) for physical
spin and weight j,m (the code uses doubled integers).
Induction on the tensor product decomposition into spin j+1/2 and
j-1/2 proves the orthonormal basis structure in exact arithmetic.
The reference explicitly flips even chronological bits with the
epsilon-dagger phase rather than reusing the production bit mask.

Compare all columns in the standard and physical basis for n=1..10.
The expected coordinate count per convention is sum 4^n=1,398,100,
including implicit common zero entries. The total number of columns
and column norms is sum 2^n=2,046. Every difference enclosure must
contain zero and have absolute upper bound below 2^-45.
A small full Gram fixture checks orthogonality numerically in
interval arithmetic. The full 1024-column Gram matrix is not formed.
The review uses the same FLINT library; overlapping enclosures are a
consistency check, not a standalone proof of exact equality.

The audit verifies the certified report hash and source hashes before
comparison. It does not reconstruct the causal trace coefficients or
switch links. These are separate subsequent gates. No old proof code
or certificate is modified. The initial run gave 6 passes and 4 failures. The reference chose
an opposite phase for the lower-spin branch (already visible for the
two-spin singlet). This convention has been corrected without altering
historical code or tolerances. Two explicit inherited-phase fixtures
and contextual mismatch diagnostics were added. Twelve tests and the
complete audit remain pending local execution.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_audit_s702a_qccc_schur_basis.py -o addopts='' -v --junitxml=evidence/s702a-qccc-schur-tests-retry.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/audit_s702a_qccc_schur_basis.py --precision-bits 96 --max-spins 10 --output evidence/s702a-qccc-schur-audit.json

Expected QCCC_SCHUR_BASIS_AUDIT_PASS, with 1,398,100 standard and
1,398,100 physical coordinates checked and 2,046 column norms.
No novelty or independent external validation claim.
