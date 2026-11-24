# S6.2 — Shared-prefix causal operator and its adjoint

Status: implementation and test fixtures; no adaptive solver or certificate.

S6.1 passed 22 structural tests and confirmed 19 histories including
the root, 18 recoverable prefixes, six terminal PSD families with
1,612,416 real Hermitian coordinates, and 127,700 raw causal residual
coordinates (not a rank or independent constraint count).

## Operator

For history h of depth k, S_h and R_h are recovered bottom-up:
S_h=Tr_F W_h at leaves; otherwise S_h=sum_g Tr_I R_g over children.
R_h=Tr_O S_h/2. The root linear output is sum_h Tr_I R_h (depth 1).
Each nonroot linear output is S_h-R_h tensor I_O. The RHS is I_P at
the root and zero elsewhere. The linear operator and affine residual
are separate. No per-leaf trace or homogeneous causal constraint.

Reduced partial traces use twice-spin labels, chronological target
axes and the established path-basis ratios. All pairings in optimization
coordinates are unweighted real Frobenius pairings.

## Adjoint

Write T_I for the trace of the last call input, T_O for the trace of
the last call output, T_F for the terminal output trace, and J for
appending an identity on O. For dual families y_h, initialize
G_empty=y_empty. Sweep the tree from root to leaves:

    P_h = T_I^*(G_parent(h)) - J^*(y_h)
    G_h = y_h + T_O^*(P_h)/2
    (E^* y)_h = T_F^*(G_h)   for terminal h only.

This follows by collecting the derivative of each recovered prefix
in its parent's flow and its own identity subtraction. Shared parent
multipliers propagate to all children. Replacing this operation by
six independent FO adjoints would be incorrect.

## Regression tests

- Complex Hermitian adjoint pairing at budgets (1,0), (1,1), (2,1),
  (1,2), (2,2), including the entire reduced four-slot tree.
- Nonuniform mixtures of valid depolarizing FO combs embed in the
  adaptive cone; recovered prefixes and S families are PSD.
- Small dense reference uses physical partial traces, not reduced
  Schur operators. Compare weighted physical residual inner products
  on arbitrary reduced Hermitian inputs for one and two slots.
- One active four-slot leaf reproduces its FO causal equations.
- Input-control-dependent order choice gives valid adaptive flows
  with nonzero independent-leaf MIX residuals. This establishes a
  distinction between the process decompositions, not a separation of
  their externally realizable channels.
- Independent three-slot dense fixture: measure the first box output
  and select the remaining order using the outcome. Explicit prefixes
  satisfy the physical flow, and recovery reconstructs them.
- Linearity, history validation and a hard prohibition on dense
  four-slot allocation in the reference module.

The three-slot dense fixture is not SU(2)-invariant; it tests the
unreduced flow only. Equivariance and labelled-to-type correspondence
remain further validation gates in S6.3. No optimizer, switch
feasibility test or numerical certificate is executed here.

Run:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_tree.py tests/test_qcs01_qccc_causal.py -o addopts='' -v --junitxml=evidence/s602-qccc-causal-tests.xml

Expected: 42 tests (22 structural and 20 causal). Not executed in
the authoring environment. The current result is QC-CC UNKNOWN,
QCS-01 UNKNOWN. Historical proof sources and evidence remain unchanged.
