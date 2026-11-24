# Sprint 4.27 — Fixed-order exclusion and channel-exchange symmetry

Status: analytic extension of the S4.25/S4.26 certificate; external audit
of the SU(2) reduction remains pending. Contract QCL-MATH-001/v0.2.1.
Evidence baseline: a80a670fd4b112ed5aa7c5142390a352870d3e2d.

## Theorem 1 (ABAB exclusion, computer-assisted)

At eta=lambda=1/2, no deterministic fixed-order comb of type ABAB
with two independent physical calls to each unknown qubit channel
reproduces the coherent CT-to-CT quantum switch for every U,V in U(2)
in the promised depolarized-unitary family. The claim is conditional on
the established exact SU(2)/causal reduction and the correctness of the
interval reconstruction and FLINT/Arb arithmetic.

Proof. A universal simulator can be Haar-twirled within its fixed order:
the promised family is closed under simultaneous target conjugation,
the target is covariant, and positivity and all causal trace equations
are convex and equivariant. Thus a universal solution implies a
covariant solution, and hence six positive reduced blocks X_j for
j=0,...,5 with sum_j (2j+1) Tr(X_j)=64. In particular it satisfies the
causal equations and the eight selected switch equalities M X=b.

With the real Frobenius pairing, the stored dual direction y yields
H_j=(M* y)_j. The interval verifier certifies
H_j-t(2j+1)I > 0 for every j, and 64t-<y,b> > 0.
Indeed, a putative feasible X gives
<y,b>=sum_j Tr(H_j X_j) >= 64t > <y,b>, a contradiction.
The shift is the exact dyadic -384444447035519 / 2^56.
The certified raw margin exceeds 27/2000 (=0.0135) at both precisions.
Neither finite-basis completeness nor optimizer convergence is needed.

Evidence: s424-abab-al-intensive.json and its .al.npz, 
s425-abab-certificate.json, s426-abab-certificate-160bit.json,
s426-certification-tests.xml. The same direction and verifier were
replayed at 96 and 160 bits. The latter run reports 6/6 positive sectors,
58.01 s and 511.70 MiB peak sampled worker RSS; 11/11 tests passed.
These are operator-run evidence, not a separate verifier implementation.

## Theorem 2 (exchange of channel labels)

Let sigma be any type order, and bar(sigma) be obtained by exchanging
every A and B while preserving chronological slot positions. Write
F_sigma(eta,lambda) for existence of a universal deterministic simulator.
Then

    F_sigma(eta,lambda) iff F_bar(sigma)(lambda,eta).

Proof. Let Q = X_C tensor I_T, and let R denote conjugation by Q.
For arbitrary Kraus families {a_i}, {b_k}, the switch has Kraus operators

    K_ik(A,B) = |0><0| tensor b_k a_i + |1><1| tensor a_i b_k.

Direct multiplication gives
K_ki(B,A)=Q K_ik(A,B) Q, so S(B,A)=R o S(A,B) o R.
This is an equality of channels for all inputs, including reference
entanglement; it does not dephase the control. Swapping the noise
parameters and U,V exchanges the promised channel families bijectively.

Given a simulator C_sigma, define D_bar(sigma)[A,B] =
R o C_sigma[B,A] o R. Each original chronological slot receives
exactly the same channel matrix after relabeling; no slots are moved,
merged, or reversed. The two Q gates are known deterministic unitaries
at the external boundaries. They require no queries, preserve CPTP
processing and the memory allowance, and preserve the fixed chronology.
Equivalently, conjugate the full comb by Q^T on P and Q on F.
Both are real unitaries here. Positivity is preserved by conjugation,
partial traces over F are invariant under its unitary, and all prefixes
are conjugated on P; the base normalization I_P is invariant.
The transformed comb therefore obeys every causal trace equation.
It is independent of the unknown U,V and works universally:
D_bar(sigma)[A,B] = R o S(B,A) o R = S(A,B).
The construction is its own inverse. QED.

The same argument applies to at-most-two queries: unused fixed slots
can be padded with independent fixed-state inputs and discarded outputs,
without changing the external channel, under the independent-call model.

At equal noises the equivalence is within one instance. Theorem 1
therefore implies BABA exclusion, without another numerical search.
The swapped eight pairs need not coincide with the original finite
inventory: the implication is about universal feasibility, not an
arbitrary finite-grid problem. The symmetry itself is analytic and
does not require a separate numerical witness or an SU(2) assumption.

## Scientific status at eta=lambda=1/2

| Order | Status | Basis |
|---|---|---|
| ABAB | EXCLUDED | interval certificate, conditional on exact reduction |
| BABA | EXCLUDED_BY_SYMMETRY | Theorem 2 applied to ABAB |
| AABB / BBAA | UNKNOWN | one representative suffices |
| ABBA / BAAB | UNKNOWN | one representative suffices |

ALL_FO, MIX, QC-CC and QCS-01 remain UNKNOWN.
Separate exclusion of all six orders would not exclude convex mixtures:
a mixture can equal a target that no component equals individually.
No claim of a time ontology, physical experiment, diamond-distance bound,
or literature novelty is made.

## Audit / reproduction

Run the evidence integrity checker and the symmetry regression suite.
The checker binds archived Git blobs and checks exact rational endpoints;
it does NOT independently reconstruct the interval matrices. For full
replay run the unchanged S4.25 verifier with the original JSON/NPZ,
using a new output filename. Do not overwrite archival evidence.

Remaining proof audit: verify Haar covariance, CG path convention and
Schur trace weights, terminal prefix elimination/positivity, link and
adjoint indexing for 4 slots, and exact coefficient reconstruction
independently. Regression agreement is not a formal proof of these
identities. Do not modify hash-bound S4.24/S4.25 sources in this sprint.

Next: run bounded S4.24 searches for AABB and ABBA separately using
order-specific reports, without reusing an ABAB primal warm start.
A failed search is UNKNOWN. Generalize the ball verifier for a new order
only once there is a positive dual candidate, with explicit slot binding
and new independent cross-checks; never feed it to the ABAB-only verifier.
