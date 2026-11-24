# S6.3 — QC-CC reduction validation

Status: mathematical argument and numerical regression fixtures; independent
mathematical review pending. No QC-CC feasibility or exclusion claim.

S6.2 reported 42 passing tests. S6.3 checks the two reductions on which
a future universal exclusion certificate depends.

## Labelled histories

Use the positive flow characterization in Wechs et al., PRX Quantum 2,
030335 (2021), Proposition 5, equations (30)–(31):
https://doi.org/10.1103/PRXQuantum.2.030335

First permute each labelled prefix or terminal matrix into chronological
axes. Let pi forget occurrence indices while retaining the sequence of
channel types. Summation over pi^{-1}(h) preserves PSD. Each labelled
child has exactly one parent; summing the flow equations over the
preimages of a type prefix produces the corresponding type-flow equation.
All slot dimensions are two. At diagonal insertion (A1=A2, B1=B2)
the link for every preimage has the same chronological coefficient.

The converse lift uses canonical occurrence labels and zero operators
elsewhere. The canonical extensions correspond bijectively to the type
children. A noncanonical history has no canonical descendant. Thus the
lift satisfies the labelled flow equations, including zero branches.
No equality between individual labelled branches is assumed.

## Universal SU(2) restriction

For simultaneous channel conjugation by V, the Choi action on each
slot is V* tensor V, and its dual process action is V tensor V*.
External target input/output transform by V*/V respectively; the
control factors are trivial. Apply the appropriate prefix or terminal
action to every block in the tree. Partial trace commutes with local
unitary conjugation on retained factors; tracing conjugated discarded
factors is invariant. Identities on output ports and the root RHS are
invariant, and all child contributions have the same retained action.

Consequently the entire tree transforms to another valid tree.
The target switch is equivariant: simultaneous conjugation of the
Kraus operators conjugates their ordered products, and depolarizing
noise is invariant. For any universal exact simulator, each rotated
tree gives the same target when linked to the original channels,
by applying its universal equality to the inverse-rotated channels.
Integrating over Haar measure preserves PSD, flows and that equality.
The invariant tree has the established Schur block representation.
This is a restriction of universal feasibility before imposing the
eight necessary finite pair equations; no claim that the finite set
itself is closed under the full continuous group is made.

## Tests

12 regression cases:
- labelled full tree and canonical extension correspondence;
- dense labelled flow aggregation at (2,0), (1,1), (2,1);
- canonical zero-branch embedding at (2,0), (2,1);
- repeated-channel link under explicit labelled-port permutation;
- dense flow covariance at one and two slots;
- covariant link on an invariant reduced lift;
- full four-slot reduced labelled aggregation across all 24 leaves;
- half-noise switch covariance.

The three-slot dense tests are limited to 1024-dimensional terminals;
the four-slot comparison uses Schur blocks only. The four-slot
comparison shares the established partial trace primitives and checks
tree aggregation, not an independent implementation of those primitives.
Random signed Hermitian matrices test linear identities, not feasibility.
Finite regression tests do not prove Haar invariance; the argument above
is the mathematical justification. No optimizer or interval replay.

Run:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_tree.py tests/test_qcs01_qccc_causal.py tests/test_qcs01_qccc_reductions.py -o addopts='' -v --junitxml=evidence/s603-qccc-reduction-tests.xml

Expected: 54 tests. New tests not executed in the authoring environment.
QC-CC and QCS-01 remain UNKNOWN. No historical proof sources modified.
