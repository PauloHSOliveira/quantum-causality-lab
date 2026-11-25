# S8.6a — Necessary QC-CC reduction

Status: internal analytic audit; independent human review pending.
Baseline: e1c97a57e1a84d7a7808d498b11cdff2c7afacd4.
No change to the certificate, witness, oracle model, or prior proof code.

## 1. Source and direction of implication

Wechs, Dourdent, Abbott and Branciard, PRX Quantum 2, 030335
(2021), https://doi.org/10.1103/PRXQuantum.2.030335,
Proposition 5 and Appendix B.2, characterize QC-CC process matrices
by positive ordered-history operators and trace-flow constraints.
Use the corrected arXiv:2101.08796v3 text. The erratum,
PRX Quantum 4, 030901 (2023),
https://doi.org/10.1103/PRXQuantum.4.030901,
concerns Proposition 7 (QC-QC); it is not a correction to the
QC-CC characterization in Proposition 5. No QC-QC characterization
is needed here.

The exclusion only uses physical simulator => positive flow =>
finite necessary system. It does not require that every finite
solution realize a universal simulator. Losing an admissible simulator
would be a restriction, not a relaxation, and would be a serious
problem; proving infeasibility of a genuine relaxation suffices.

## 2. Direct necessity from instruments

Fix an admissible deterministic simulator. The external past and future
are four-dimensional control-target systems. Its known maps are
instruments selecting the next type of call from a classical history,
with arbitrary finite quantum memory. Store the entire classical
record as orthogonal memory sectors. Within each ordered history,
all intermediate measurements and adaptive operations are composed
as CP maps on that record and quantum memory. Coarse-grain outcomes
that select the same next call by summing CP maps, keeping the record
in the retained memory. The sum over all possible next calls is
trace preserving on reachable inputs. Instruments may be extended
arbitrarily to unreachable memory sectors to be complete. Nothing here
requires outcome probabilities to be independent of the input or oracle.

Pad each stopped branch to four calls (two of each type): retain
its already computed external output in memory; prepare dummy states
for remaining calls and discard their outputs. The dummy calls are
independent memoryless CPTP uses. Their trace-preserving action leaves
the retained output and any external reference unchanged. Label calls
by occurrence A1,A2,B1,B2. The circuit is then a classical-order
four-slot instrument tree for distinct slots, even though we later
insert the same channel in both A slots and both B slots.

For an ordered labelled prefix s, cut just before its last oracle.
Leave previous oracle inputs and outputs open (do not insert their
channels). Construct its chronological Choi operator by composing
the known branch CP operations on the open wires and tracing out the
retained private memory. It is PSD: equivalently prepare independent
unnormalized Bell pairs for every open input, feed the corresponding
halves into the branch CP network, retain reference halves and open
outputs, then trace private memory. The same construction at the
terminal output defines a PSD W_s. Classical histories add as CP
branches, not amplitudes.

At an internal cut, summing all next-call instrument branches and
discarding the next oracle input and private memory is equivalent
to discarding the incoming memory after the preceding cut. In Choi
coordinates the newly open last-oracle output contributes an identity
factor. To verify this identity, apply the trace-preserving sum of
the instrument maps to an arbitrary matrix on memory and the last
oracle output tensor an arbitrary reference; tracing its outputs is
the trace of that input. By linearity this also holds for each Bell
matrix unit. Thus the sum of the child partial traces equals the parent
prefix tensor I on the last output. At the root the same identity
gives I_P. At the leaf the final known trace-preserving channel
(with its internal outcomes summed) gives the identical relation
after tracing the external future. These are the chronological versions
of the three trace-flow equations. Classical branch operators need
not themselves be trace preserving. This necessity argument works
with arbitrary finite ancillary dimensions; the open-port dimensions
do not depend on the dimensions of private memory.

If one permits a continuous classical outcome space, the sums are
integrals of positive operators in finite-dimensional open-port spaces.
The finite type branches and linear trace identities still follow
by integration of the instrument measures. No finite enumeration of
private outcomes is assumed.

## 3. Exact type quotient

Let S_k be the ordered length-k tuples of distinct labels from
{A1,A2,B1,B2}, and pi(s) the type word. Each labelled edge
s -> (s,l) maps to a type edge h -> h type(l). For a fixed h
and admissible type child g, the disjoint union of all labelled
children over s in pi^-1(h) whose types are g is exactly pi^-1(g):
delete the final label to obtain the unique parent. Consequently
summing the labelled equations over the entire fiber gives each
child term exactly once, with no multiplicity factor. Chronological
permutations make the open spaces identical within a fiber and
commute with the last-port trace. Define R_h and W_h as sums of
the corresponding permuted PSD matrices. The root, internal and
terminal equations (7)-(9) follow, including the root identity once.
On diagonal insertion all kernels within a terminal fiber coincide,
so the aggregate external map is unchanged.

For completeness the canonical lift maps the kth occurrence of type
A or B to its kth label. Every admissible type extension has exactly
one canonical labelled extension, including at the root. A noncanonical
prefix has no canonical descendant, since a canonical word's every
prefix is canonical. Assign all noncanonical operators zero, and
assign each canonical node its type operator after reversing the
port permutation. At canonical nodes the zero children vanish and
the remaining sum is exactly the type equation; at noncanonical nodes
both sides vanish. The terminal equation has the same property.
This proves the lift's trace-flow compatibility; Proposition 5
would give a labelled realization. The lift is not required for
exclusion. The accompanying independent finite topology audit
enumerates every labelled history and edge, including the zero branches.

## 4. From flow to the finite necessary system

Tracing the final output identity of each flow equation determines
R_h uniquely as half of the last-output partial trace of S_h.
All recovered prefixes remain positive by closure under sums, traces
and positive scaling. Trace-flow implies the terminal physical trace
4 * 2^4 = 64. Twirling preserves the flow cone and all continuous
promise identities. For approximate simulation let e be the supremum
of half-diamond error over the entire continuous promise. At each
fixed pair, each rotated simulator has error <= e by covariance and
unitary invariance; averaging gives error <= e by convexity. Only
after this averaging restrict to the eight selected pairs. They need
not represent all rotations, form a design, or constitute a hard set
for arbitrary untwirled simulators. The necessary finite system is
satisfied by the twirled exact simulator if one exists. A positive
dual separation contradicts that implication.

## 5. Scope

This expands the argument underlying manuscript Sections 4.1-4.6
and addresses the second review P1-1 and P2-2. The topology audit
checks the combinatorial identities, not arbitrary CP instrument
semantics or the full quantum reduction. No claim of formal
machine-checked mathematics, external replication or novelty.
