# S6.1 — Chronological adaptive QC-CC tree formulation

Status: design and structural inventory. No QC-CC feasibility test or
certificate. Supersedes the schematic formulation of QCL-QCCC-005
for the next implementation stage; that historical file is retained.

## Scope and literature

QCS-01 uses independent calls to two unknown memoryless qubit channels
A=(Ad_U+D)/2 and B=(Ad_V+D)/2, with U,V independent, and requires
the complete coherent CT-to-CT switch. The call budget is (2,2).
The control input is part of P, not a fixed state. The first choice
may be an instrument on P; subsequent choices can depend on previous
outcomes and quantum memory through classical instruments.

Normative characterization: Wechs, Dourdent, Abbott and Branciard,
PRX Quantum 2, 030335 (2021), Proposition 5, Eqs. (30)–(31),
https://doi.org/10.1103/PRXQuantum.2.030335 ;
https://arxiv.org/abs/2101.08796. See also the 2023 erratum,
https://doi.org/10.1103/PRXQuantum.4.030901.

Related work: https://doi.org/10.1038/s41467-025-64996-6 .
Two November 2026 preprints, https://arxiv.org/abs/2611.10615
and https://arxiv.org/abs/2611.16229 , claim finite-query exact
impossibility for general channels. Those statements do not directly
settle this restricted half-depolarized unitary promise. A detailed
comparison is required before any novelty claim; do not treat this
project as having established a general impossibility theorem.

## Type-history quotient

First pad unused calls after any early termination: store the intended
output in memory, fill the remaining slots using dummy states and discard
the corresponding outputs. This preserves the external channel for
independent memoryless CPTP calls.

Use the distinct labelled ports A1,A2,B1,B2 as in Proposition 5.
For each nonempty labelled ordered history, write R for the prefix
operator up to and including the input of its last call, and W for
the terminal operator including F. Permute each operator into
chronological physical order before aggregating histories of the same
type. The axes at prefix h of length k are

    P,I1,O1,...,I_(k-1),O_(k-1),Ik.

Terminal W_h has axes P,I1,O1,...,I4,O4,F. P,F each have dimension
4, and each slot input/output dimension 2. Relabelling commutes with
the local partial traces once both sides use this chronological order.

Sum R and W over labelled histories with the same type word.
Positivity is preserved, and summing the labelled flow equations gives
the equations below: each child has exactly one labelled parent, and
the child groups partition the sum. At the diagonal channel insertion
the chronological link depends only on the type word, so aggregation
preserves the target. Conversely, lift a type tree into the labelled
tree by naming the first occurrence of A as A1 and its second as A2,
and likewise for B. Place zero operators on other labelled histories.
The admissible extensions of each canonical prefix correspond
one-to-one to its admissible type children, so the labelled equations
hold, including on zero branches. Proposition 5 then supplies a
physical realization valid even for independent named CPTP fillings.
This proves equivalence for the diagonal repeated-channel problem
subject to the stated characterization and padding assumptions.
No assumption of equality of individual labelled operators is needed.

## Explicit positive flow model

Let H_k contain all length-k type histories with counts at most (2,2),
and child(h) the one-letter extensions in H_(k+1).
The root is empty. Counts are 1,2,4,6,6.
There are 18 prefix PSD families R_h and six terminal PSD families W_h.

Root:
    sum_{c=A,B} Tr_I1 R_c = I_P.

For each h of length k=1,2,3:
    sum_{g in child(h)} Tr_I_(k+1) R_g = R_h tensor I_Ok.

For each h of length 4:
    Tr_F W_h = R_h tensor I_O4.

Require every R_h and W_h PSD. These are instrument completeness
conditions summed over the possible next choices, not independent
normalization constraints per terminal order. In particular it is
incorrect to enforce the MIX homogeneous causal constraint on each W_h.
A terminal branch can have probability depending on the channel or
external input. MIX embeds by distributing normalized FO prefix
operators with fixed weights and aggregating at shared prefixes.

The external channel at pair i is sum_h L_(h,i)(W_h). The same W_h
must be used at every pair. The individual four-slot links are multilinear
before repeated-channel insertion. On the diagonal the degree is at
most two in each channel; do not impose linearity there.

## Eliminate all explicit prefixes

For any six PSD terminal matrices define recursively from the leaves:

    S_h = Tr_F W_h                                  (|h|=4)
    S_h = sum_{g in child(h)} Tr_I_(k+1) R_g          (1<=|h|=k<4)
    R_h = (1/2) Tr_Ok S_h.

The recursion consists only of sums, positive partial traces and
positive scalar factors, so all recovered R_h are PSD. Every physical
solution satisfies this recursion, by tracing the corresponding flow
equation over O_k. Conversely if the residual equations below hold,
the recovered operators witness the explicit positive flow model.
Thus the elimination is exact, not a relaxation.

    E_empty = sum_{c=A,B} Tr_I1 R_c - I_P
    E_h = S_h - R_h tensor I_Ok       (each nonempty h).

There are 19 residual families, one at the root and one for each
nonempty history. The global trace constraint follows by tracing
these equations, level by level:
sum_{|h|=k} Tr R_h = 4*2^(k-1) and sum_h Tr W_h = 64.
It may be added explicitly to use the same PSD trace-slice optimizer.
It is not a fixed per-order trace constraint.

## SU(2) reduction and computational contract

Haar-average the entire adaptive tree under simultaneous rotations of
all target and slot systems, keeping controls unrotated. The PSD and
flow equations are equivariant under these local conjugations;
partial traces and sums commute with averaging. The universal target
covariance preserves the aggregate link equality. Hence a universal
simulator gives an invariant tree. In the chronological reduced basis
a depth-k prefix has 2k target spins and one unrotated control;
its S_h has 2k+1 spins and one control. Tr_F traces one target spin
and the final control. A terminal has ten target spins and two
controls, exactly the existing six FO/MIX terminal layouts.
The weighted trace is sum_h,j (2j+1)Tr W_(h,j)=64.

The existing reduced trace_last, append_identity and their coordinate
adjoints are candidates for reuse. Derive the full tree adjoint by
reverse accumulation through each shared ancestor; do not use a
separate FO adjoint per leaf. Root RHS is I_P in reduced coordinates,
zero at other stages. Unweighted real Hilbert–Schmidt coordinates
must remain distinct from physical weighted trace. The spectral
certificate can use the same global trace-slice inequality with the
NEW adaptive causal adjoint, not the old MIX adjoint.

Use the same eight frozen pairs as necessary equations initially.
Infeasibility there excludes universal QC-CC; feasibility there
does not establish a universal simulator. No symmetry reduction of
the pair set beyond the established universal twirl is assumed.

## Implementation gates

S6.1: tree topology and exact integer capacity inventory only.
S6.2: independent dense small-budget reference and reduced tree
causal map/adjoint. Validate explicit vs eliminated flows, arbitrary
Hermitian inputs, adjoint identities, PSD recovered prefixes, trace
accounting, FO and MIX embedding, and an adaptive instrument branch
not constrained to a scalar-normalized FO leaf. Use 1+1 and 2+1
fixtures before four-slot reduced tests; do not allocate a dense
four-slot problem by default.
S6.3: independently verify SU(2) equivariance, chronological quotient,
and labelled flow comparisons; audit mathematical assumptions.
S6.4: joint operator and cache/resource probe with reused links.
S6.5: bounded numerical search and optimizer-free replay.
S6.6: independent interval reconstruction and positive margin or UNKNOWN.

S6.1 structural command:
    python -c 'from qclab.qcs01_qccc_tree import inventory; import json; print(json.dumps(inventory(), indent=2))'
    python -m pytest tests/test_qcs01_qccc_tree.py -o addopts='' -v

The six terminal families have 1,612,416 real Hermitian reduced
coordinates in total (not independent affine variables after causal
constraints). Inventory counts are not solver memory estimates.
Tests have not been run by the authoring environment. QC-CC and
QCS-01 remain UNKNOWN. The independent reduction review remains pending.
