# Sprint 5.2 — MIX cone primitives

S4.31 operator validation: ALL_FO_ARCHIVE_AUDIT_PASS, 42 tests passed.
Independent analytic reduction audit remains pending.

This sprint implements the numerical building blocks of the S5.1 model
without changing any archived FO source. Each branch has its own
subnormalized terminal blocks. The global physical trace is 64, not
64 per branch. The probability is the branch physical trace divided
by 64. The causal constraint is homogeneous, including zero branches.

The implementation deliberately uses twice-spin keys j2=0,2,4,6,8,10,
as in the causal module; the irrep weight is j2+1. Existing link code
uses integer spin j and will need an explicit conversion in S5.3.
The support oracle minimizes across all 36 weighted eigenvalue minima
and returns a single global trace-budget atom, not six atoms.

Run:
    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_mix_cone.py -o addopts='' -v

Expected: 13 cases. Tests cover 1/2/4-slot adjoint identity,
subnormalized normalized-comb fixtures, zero branch, linearity,
dense block-diagonal oracle comparison, irrep weighting, trace budget,
full six-order oracle and input rejection. New tests have not run
in the authoring environment.

Next gate: combine the homogeneous causal maps with all six cached
chronological links and a shared output residual (S5.3). Test joint
adjoint against a dense/small reference, verify target subtraction
occurs only once, and establish memory/time preflight. No numerical
search or MIX certificate in S5.2.

MIX, QC-CC, QCS-01 remain UNKNOWN.
