# S7.2b — Alternative causal coefficient reconstruction

S7.2a operator reports QCCC_SCHUR_BASIS_AUDIT_PASS at 96 bits,
covering all spin sizes 1..10, 2,796,200 coordinates in both
conventions including implicit common zeros, and 2,046 column norms.
The retry JUnit report has not yet been supplied to the reviewer.

## Method

For a coupling path r of n spins with final doubled spin j and
parent doubled spin p, generate the real computational columns
using the S7.2a highest-weight/total-lowering construction.
Compute the overlap

    C_r(m,b) = <r_parent,u tensor b | r,m>,
    u = m-(1-2b), b in {0,1}.

Magnetic selection removes all other u. Parent-path orthogonality
and the inductive tensor-product decomposition imply that only the
actual parent path occurs. Off-path overlaps are sampled as an
additional check, not exhaustively enumerated. Local pseudoreality
unitaries cancel in these overlaps and in a traced final factor.

For two paths r,s sharing j,p, the reduced partial-trace coefficient
is the sum over b of C_r(p+1-2b,b) C_s(p+1-2b,b), evaluating the
parent highest magnetic component. The reduced appended-identity
coefficient is the sum over b of C_r(j,b) C_s(j,b), evaluating the
child highest magnetic component. Both reductions are covariant,
so the coefficients determine all magnetic components. The original
formulas predict respectively (j+1)/(p+1) and 1, with cross-parent
terms zero by the intertwiner structure. Compare every same-parent
multiplicity pair, not just squared diagonal amplitudes.

Independently assemble unweighted coordinate adjoints from those
overlaps, compare every entry of their actions on deterministic
complex Hermitian dyadic fixtures. For trace, use one control for
n=2..9 and two controls with final-control trace for n=10 (the
actual four-slot terminal layout). Appended identity uses one control.
This covers all spin sizes of the causal primitives. It is not an
exhaustive matrix-unit test of both maps; cross-parent zeros follow
analytically and are sampled. No actual archived multiplier is used
in the matrix fixture. The alternative reconstruction does not
reuse production parent groups, dimension ratios or adjoints.
It does reuse the validated phase-aligned S7.2a ladder and FLINT.

Require interval differences to contain zero with absolute upper
bound below 2^-45, same as S7.2a. Bind the certified report and
production source hashes, and the exact S7.2a source hashes reported
by the successful audit. Historical proof sources are not changed.

## Run

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_audit_s702b_qccc_causal_coefficients.py -o addopts='' -v --junitxml=evidence/s702b-qccc-causal-tests.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/audit_s702b_qccc_causal_coefficients.py --precision-bits 96 --max-spins 10 --output evidence/s702b-qccc-causal-audit.json

Expected eight passing tests and QCCC_CAUSAL_COEFFICIENT_AUDIT_PASS,
with nine spin-size transitions and zero optimizer calls. Neither
has been executed in the authoring environment. Next review the
independent physical link coefficients and switch target, then
reconstruct the entire archived certificate using alternative
coefficients. No new exclusion, external review or novelty claim.
