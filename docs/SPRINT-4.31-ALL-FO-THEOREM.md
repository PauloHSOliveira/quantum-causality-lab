# Sprint 4.31 — ALL_FO exclusion at half depolarizing noise

## Result and scope

At eta=lambda=1/2, no deterministic fixed-order quantum comb with at most
two independent calls per unknown qubit channel universally simulates
the coherent CT-to-CT quantum switch on the promised depolarized-unitary
families. This is a computer-assisted result conditional on the exact
SU(2) and causal reduction and sound interval implementation; an
independent audit of these prerequisites remains pending.

## Proof

The six type orders are AABB, ABAB, ABBA, BAAB, BABA and BBAA.
A universal simulator in each order can be Haar-twirled under simultaneous
target conjugation within that order. This preserves positivity, causal
normalizations and universal equality (not necessarily equality on an
arbitrary nonclosed finite test set). Its invariant terminal operator
has six positive blocks X_j of sizes 168,360,300,140,36,4 and
sum_j (2j+1) Tr(X_j)=64. All causal constraints and the eight frozen
test-pair switch equalities M_sigma X=b are necessary.

For each representative sigma in {ABAB,AABB,ABBA}, the archived interval
verifier certifies a dual direction y_sigma and a dyadic t_sigma such
that every H_j=(M_sigma* y_sigma)_j satisfies
H_j-t_sigma(2j+1)I > 0 and 64 t_sigma-<y_sigma,b> > 0.
The coordinate pairing is real Frobenius. Any feasible X contradicts
<y_sigma,b>=sum_j Tr(H_j X_j)>=64 t_sigma.
The six congruence checks are sufficient for positive definiteness;
the approximate eigenvectors are dyadic matrices, not assumed exact
eigenvectors. The proof uses only the finite necessary constraints of a
universal covariant simulator; it does not need completeness of the
eight pairs or numerical optimizer convergence.

By the S4.27 channel exchange theorem, swapping A and B while
conjugating the external control by X before and after the switch
preserves universal feasibility at equal noise. Hence the excluded
representatives imply BABA, BBAA and BAAB exclusion respectively.
Unused slots may be padded with independent fixed-state queries
whose outputs are discarded. Thus the union of six fixed-order sets
contains no exact universal simulator.

## Evidence

Pinned archive: 9bf9a8ea4070edecdee8545b575dff8c7849b3eb.
Three original witnesses and six accepted replay reports are bound
by Git blob and SHA-256 checks in scripts/audit_s431_all_fo_evidence.py.

| Representative | Other order | Strict raw lower bound | Precisions |
|---|---|---:|---|
| ABAB | BABA | 27/2000 | 96,160 |
| AABB | BBAA | 7/250 | 96,160 |
| ABBA | BAAB | 7/500 | 96,160 |

Use the successful AABB 96-bit retry and ABBA 96-bit replay; preserve
the unsuccessful worker report and older ABBA certificate as history,
but do not use them as current provenance. All accepted certificates
match their respective report/witness hashes across precisions.
Use min(recorded endpoint, 64*t - rhs_upper_endpoint) as the exact
conservative reported lower bound. Independently rounded endpoints
can differ by several dyadic units, with no effect on strict positivity.

Reproduction: run the archive audit, then use the existing S4.25/S4.29
interval verifiers with fresh output filenames if full replay is desired.
The audit verifies bytes and endpoint inequalities, not reconstructed
matrices. Cross-precision runs use the same witness and arithmetic
implementation, not independent proofs.

## Scientific status

FO: EXCLUDED conditional on established reductions and certificates.
MIX: UNKNOWN. QC-CC: UNKNOWN. QCS-01: UNKNOWN.
Separate dual directions do not form a common separating functional.
No claim of a diamond-norm bound, physical experiment, time ontology,
or literature novelty follows. External mathematical review and
literature comparison are required before publication.

Do not edit any historical hash-bound optimizer or verifier source.
