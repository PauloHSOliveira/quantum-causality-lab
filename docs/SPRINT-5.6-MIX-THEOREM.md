# S5.6 — Common-dual exclusion of randomized fixed orders

## Statement

Consider independent black-box qubit channels
A=(1/2) U(.)U†+(1/2)D and B=(1/2)V(.)V†+(1/2)D, where D is
the completely depolarizing channel and U,V range independently over U(2).
The target is the coherent control-target to control-target quantum switch.
MIX consists of convex mixtures of deterministic fixed chronological
strategies, with probabilities independent of the unknown channels,
using at most two independent calls to each channel.

**Computer-assisted theorem (conditional on the established exact
SU(2)/causal reduction and sound interval implementation):** no such MIX
strategy reproduces the target exactly for all U,V.

This theorem does not exclude classical adaptive order (QC-CC),
does not establish a diamond-norm error bound, and does not establish
impossibility for other noise levels or query budgets.

## Proof

Pad unused calls by independent dummy inputs and discard their outputs.
For each complete chronological type order o in {AABB, ABAB, ABBA,
BAAB, BABA, BBAA}, combine the normalized fixed-order combs of that
type into a single one, weighted by its total probability.
The probabilities are fixed before interacting with the channels.

Haar-average each weighted branch under the same simultaneous SU(2)
action. Covariance of the universal switch target ensures that the
aggregate equality is preserved; causality, positivity and weights
are preserved separately. Use the established reduced terminal blocks
X[o,j] >= 0, j=0,...,5, with dimensions 168,360,300,140,36,4.
The global physical trace is sum_o,j (2j+1)Tr X[o,j]=64.

Each branch satisfies D(X[o])=0, with D=C-(T/64)b_c.
At each of eight frozen pairs, sum_o L[o,i](X[o])=S_i.
These are necessary equations for a universal simulation, regardless
of whether the eight pairs span a complete basis.

For the archived Hermitian causal multipliers z[o] and the shared
switch multipliers Y_i, form H[o,j]=D*(z[o])[j]+sum_i L[o,i]*(Y_i)[j]
in unweighted real Frobenius coordinates. Let beta=sum_i <Y_i,S_i>.
The adjoint correction is -(2j+1)<z[o],b_c>I/64.
For a feasible mixture the equations imply beta=sum_o,j <H[o,j],X[o,j]>.

The verifier uses exact binary64 dyadic inputs, algebraic noisy
channel Choi matrices and interval CG/link contractions. The 96- and
160-bit reports both verify H[o,j]-t(2j+1)I positive definite for
every order and spin, using the SAME t=-1322082063913725/2^57.
The upper endpoint on beta gives 64t-beta > 999/1000000.
For every feasible mixture positivity and trace normalization would
then imply beta >= 64t > beta. Contradiction.

The archived certificates therefore exclude the entire convex class,
not just the six fixed-order subclasses.

## Evidence and reproducibility

- Candidate: evidence/s543-mix-dual-polish.json
- Dual archive: evidence/s543-mix-dual-polish.dual.npz
- Candidate SHA-256: eb16401e8579ce2429f9d19e94a0b003ea6ab9e4eac87821e0195cadf8297553
- Witness SHA-256: 20e2d964d1f08488cfcca7a0d198526196ffdbc2352a2215fdd939f40a4af3b6
- Certificate reports: evidence/s505-mix-certificate-{96,160}bit.json
- Exact margins: 79228162514247366034649101 / 2^96 and
  1461501637330589848200220499985816748644774923 / 2^160.
- Both runs used python-flint 0.9.0, all 36 sectors passed, no
  optimization calls; RSS samples peaked at 699.64 and 719.75 MiB.
- Archived certification tests: 10 passed; consolidated regression:
  736 passed, 3 skipped, zero failures, 3 CVXPY warnings (63.82 s).

Run the archive audit:

    python scripts/audit_s506_mix_evidence.py

Run the audit regression:

    python -m pytest tests/test_audit_s506_mix_evidence.py -o addopts='' -v

For actual interval reconstruction use the command in S5.5 with a
new output filename. The archive audit checks pinned bytes, hashes,
reported status, scope and exact rational endpoints. It does not
reconstruct the interval matrices. The two precision runs use the
same witness, implementation and reduction; they are not independent
proofs. Independent mathematical review, literature/novelty review,
and the QC-CC problem remain open. Remote CI is unavailable due to
the owner's reported exhausted Actions minutes; local test evidence
is archived. No proof of an ontology of time is implied.
