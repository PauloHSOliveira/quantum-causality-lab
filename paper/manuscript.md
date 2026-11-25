# A finite-query obstruction to quantum switch simulation for depolarized qubit unitaries

**Manuscript v0.3 — 25 November 2026 — revised draft for expert review**

Author name, affiliation, correspondence address and ORCID to be confirmed by the human author before submission.

## Abstract

We consider deterministic quantum circuits with classical control of causal order (QC-CC) using at most two independent calls to each of two unknown qubit channels, each promised to be a unitary conjugation mixed with complete depolarization at weight one half. The desired output is the full coherent control-target quantum switch channel. A chronological history quotient, elimination of intermediate positive operators and simultaneous SU(2) twirling reduce universal feasibility to a necessary finite semidefinite system with six terminal orders and eight deterministically selected rotation pairs. An archived dual witness separates this system with certified margin exceeding 0.000999. Two internal ball-arithmetic reconstruction paths and a third reconstruction path using integer fixed-point enclosures and exact Gaussian-integer congruence tests verify all 36 shifted terminal blocks. The third path does not use FLINT/Arb; all paths share the mathematical reduction, rotation inventory and witness. Conditional on the stated analytic and software assumptions, the witness excludes exact QC-CC simulation and yields a worst-case half-diamond error lower bound of approximately 3.0142562 × 10⁻⁴. An explicit classically controlled strategy supplies an error upper bound of 13/32 at the central promise. A type-count adaptive hybrid argument gives a nonzero, small noise neighborhood of strict exclusion. Internal reproduction, a fixed-witness subset sensitivity study, an exact original-coordinate spectral perturbation budget and 72 perturbed-block positivity checks document the computational evidence. For the fixed-noise promise we characterize the quadratic restriction kernel, give a physical counterexample to generic polynomial extension and establish deterministic finite-query encoding rigidity on convex input domains. We do not claim an optimal error, minimum pair count, general finite-query impossibility, experimental advantage, external replication or established priority.

**Keywords:** quantum switch; classically controlled causal order; noisy quantum channels; quantum combs; semidefinite programming; rigorous computation; diamond norm.

## 1. Introduction

A quantum circuit ordinarily connects operations through a specified sequence of uses. Classically controlled causal order enlarges this model by allowing the next operation to be selected on the basis of classical instrument outcomes, with quantum memory retained between calls [1,2]. The quantum switch instead uses a coherent quantum control of the two possible orders of a pair of channels [3].

For arbitrary unknown channels, finite-query obstructions are known, including computer-assisted results for two calls to each channel [4] and recent general finite-budget impossibility preprints [5,6]. The unitary promise changes the situation: when one of the channels is unitary, deterministic exact simulations with an extra call to that channel exist [4]. Hence an obstruction established over an unrestricted channel family need not survive a restriction of the inputs.

Here we study a continuous family strictly between the unitary and completely depolarizing cases. The noise model and noise strengths are known to the simulator, while the unitary components are unknown. The question is whether a single deterministic classically ordered adaptive circuit can reproduce the coherent switch for every pair in this family, using at most two queries per channel.

Our contributions within this model are:

1. A computer-assisted exclusion of universal exact QC-CC(2,2) simulation at depolarizing weights (1/2,1/2).
2. Three internal coefficient reconstruction paths, one without FLINT/Arb, and exact acceptance inequalities for the same archived dual witness.
3. An explicit operational error lower bound, a constructive upper bound, and a strengthened local noise stability corollary.
4. A deterministic pair-selection audit, fixed-witness sensitivity analysis and archived reproduction package.

These contributions are stated relative to the positive-flow characterization of QC-CCs, the mathematical reductions proved below, and the correctness of the archived outward-enclosure and integer calculations. The computational results have been reproduced within the project but have not yet undergone independent external review.

## 2. Oracle model and target transformation

Let \(\mathcal D\) denote complete qubit depolarization:

\[
\mathcal D(\rho)=\operatorname{Tr}(\rho)I_2/2.
\]

For \(U,V\in SU(2)\) and \(\eta,\lambda\in[0,1]\), define

\[
A_{\eta,U}=(1-\eta)\operatorname{Ad}_U+\eta\mathcal D,
\qquad B_{\lambda,V}=(1-\lambda)\operatorname{Ad}_V+\lambda\mathcal D,
\tag{1}
\]

where \(\operatorname{Ad}_U(\rho)=U\rho U^\dagger\). Global phases do not affect the channels. The unitary components are independent unknowns. The central promise is \(\eta=\lambda=1/2\).

Calls are independent memoryless channel uses, including when the same unknown channel is queried twice. No implementation-specific dilation, environmental output, classical noise flag, controlled version of an oracle, or inverse oracle is supplied. The circuit may use arbitrary finite-dimensional ancillary quantum memory, known operations, measurements and classical feed-forward. Its internal operations may depend on the known noise strengths but not directly on the unknown \(U,V\). Only deterministic implementations are considered.

The external past \(P\) and future \(F\) each contain a control qubit \(C\) and target qubit \(T\), of total dimension four. For Kraus families \(\{a_i\}\) and \(\{b_k\}\) of \(A,B\), the target channel \(\mathcal S(A,B)\) has Kraus operators

\[
K_{ik}=|0\rangle\langle0|\otimes b_ka_i+
|1\rangle\langle1|\otimes a_ib_k.
\tag{2}
\]

This construction is invariant under a change of Kraus representation and is CPTP. It retains coherence between the two orders; the target is not a classical mixture, a fixed-control measurement statistic, or a target-only reduced channel.

We use the unnormalized input-output Choi convention

\[
J(\Phi)=\sum_{r,s}|r\rangle\langle s|\otimes\Phi(|r\rangle\langle s|).
\tag{3}
\]

The slot Choi matrices are 4-by-4 with trace two; external channel Choi matrices are 16-by-16 with trace four. All coordinate adjoints below are taken with the real, unweighted Hilbert–Schmidt pairing \(\langle M,N\rangle=\operatorname{Re}\operatorname{Tr}(M^\dagger N)\).

For any admissible simulator \(\mathcal C\), define

\[
e_{\eta,\lambda}(\mathcal C)=
\sup_{U,V\in SU(2)}
\frac12\|\mathcal C(A_{\eta,U},B_{\lambda,V})-
\mathcal S(A_{\eta,U},B_{\lambda,V})\|_\diamond.
\tag{4}
\]

The diamond norm includes optimization over an external reference. The error is worst-case over the continuous promise, not an average over rotations.

## 3. Main results

**Result 1 (computer-assisted exact exclusion).** Under the oracle assumptions in Section 2, no deterministic QC-CC strategy with at most two queries to each channel exactly realizes \(\mathcal S(A_{1/2,U},B_{1/2,V})\) for all \(U,V\in SU(2)\), subject to the positive-flow characterization and verified coefficient reconstruction described in Sections 4–6.

**Result 2 (quantitative error).** Under the same assumptions, every admissible strategy satisfies

\[
e_{1/2,1/2}(\mathcal C)\ge B,
\quad
B=\frac{412646679761716699228119109375}
{1368983420083973489278845917855744}
\approx 0.00030142562262471006.
\tag{5}
\]

The rational expression, not its decimal display, is the certified lower bound.

**Corollary 3 (local noise stability).** Let \(a=|\eta-1/2|\), \(b=|\lambda-1/2|\), and let \(e_*(\eta,\lambda)\) be the infimum of (4) over admissible deterministic strategies. Then

\[
e_*(\eta,\lambda)\ge \max\{0,B-\tfrac94(a+b)\}
\ge \max\{0,B-\tfrac92\max(a,b)\}.
\tag{6}
\]

In particular the open region \(a+b<4B/9\) is excluded. The largest centered open square guaranteed by this linear bound has radius \(2B/9\approx 6.69835\times10^{-5}\). On the closed square \([9999/20000,10001/20000]^2\), the bound is \(B-9/40000>0\), approximately \(7.64256\times10^{-5}\).

**Proposition 4 (constructive approximation).** A deterministic QC-CC strategy using one query to each channel has worst-case half-diamond error exactly \(\frac12(1-\frac34\eta\lambda)\). It follows in particular that

\[
B\le e_*(1/2,1/2)\le13/32 .
\tag{6a}
\]

Neither endpoint is asserted to be optimal. The upper bound is the error of a specific dephased-control strategy, not an optimized simulation.

## 4. Analytic reduction

### 4.1 Padding and chronological history quotient

The positive-flow characterization in Proposition 5 of Wechs et al. [1,2] describes QC-CCs by positive operators associated with ordered histories of distinct labelled slots. For our problem take labels \(A_1,A_2,B_1,B_2\). A strategy that stops before using its full budget can retain its intended output in memory and fill the unused slots with dummy inputs, discarding the corresponding outputs. This does not change the external channel for independent memoryless CPTP calls.

For every labelled history, permute its ports into chronological order. Forget the occurrence labels but keep the channel-type word. The set of words of length four is

\[
\mathcal H_4=\{AABB,ABAB,ABBA,BAAB,BABA,BBAA\}.
\]

Let \(\mathcal H_k\) be all length-\(k\) words with at most two occurrences of each letter. Their counts at depths 0 through 4 are \(1,2,4,6,6\). For each nonempty history \(h\in\mathcal H_k\), let \(R_h\) be the positive prefix operator with axes \(P,I_1,O_1,\ldots,I_{k-1},O_{k-1},I_k\). For a terminal history \(h\) let \(W_h\) be positive with axes \(P,I_1,O_1,\ldots,I_4,O_4,F\).

Summation over labelled preimages of a type history gives a positive type-history operator. Each labelled child has exactly one parent; summing the labelled normalization equations therefore gives

\[
\sum_{c\in\mathcal H_1}\operatorname{Tr}_{I_1}R_c=I_P,
\tag{7}
\]

\[
\sum_{g\in\operatorname{child}(h)}\operatorname{Tr}_{I_{k+1}}R_g
=R_h\otimes I_{O_k}\quad(1\le k<4),
\tag{8}
\]

\[
\operatorname{Tr}_F W_h=R_h\otimes I_{O_4}\quad(|h|=4).
\tag{9}
\]

Relabelling preserves the chronological partial traces. After diagonal insertion \(A_1=A_2=A, B_1=B_2=B\), all preimages of a type history have the same link kernel. Hence the aggregate output is unchanged.

Conversely, a type tree can be lifted into the labelled tree by naming the first occurrence of each type with index 1 and the second with index 2, and assigning zero to noncanonical labelled histories. Every admissible type child corresponds to exactly one canonical child. Noncanonical prefixes have no canonical descendants, so the zero-branch equations also hold. Equations (7)–(9) thus reproduce the labelled positive-flow equations. The cited characterization yields a QC-CC realization of the lifted tree.

In particular, terminal branches need not be separately normalized combs. Their weights can depend on the external input and on channel outcomes. Replacing this model with a convex mixture of independently normalized fixed orders would be a restriction and would not establish Result 1.

**Direct necessity and exact quotient.** Proposition 5 of [1] and its Appendix B.2 supply the ordered-history characterization; [2] corrects Proposition 7 for QC-QC, not the QC-CC characterization used here. Necessity can also be obtained directly: retain the classical instrument record in orthogonal memory sectors, compose known CP maps along each branch, and sum outcomes selecting the same next type while retaining the private record. Open all oracle ports, feed unnormalized Bell pairs into the open inputs, retain their references and open outputs, and trace private memory. The resulting cut and terminal Choi operators are positive. Summing the next-call instrument and tracing its output gives the trace of its incoming memory and previous oracle output; applied to Bell matrix units this gives exactly the parent prefix tensored with identity on that output. The root and final known channel give (7) and (9) by the same trace-preserving identity. This argument does not bound private finite-dimensional memory or require branch weights independent of oracle outcomes. Continuous classical records can be integrated in the finite-dimensional open-port spaces.

More explicitly, for labelled prefixes \(s\) write \(\pi(s)\) for the type word. For each type edge \(h\to g\), all labelled children of elements of \(\pi^{-1}(h)\) having type \(g\) form a disjoint partition of \(\pi^{-1}(g)\), since deleting the final label gives a unique parent. Thus no extra multiplicities appear in (8). The canonical lift labels occurrences consecutively; every admissible extension of a canonical prefix has exactly one canonical child of that type, and a noncanonical prefix has no canonical descendant. Zero assignments therefore satisfy all noncanonical flow equations. The finite S8.6a audit enumerates 65 labelled nodes, 19 type nodes, 64 labelled edges, 18 canonical edges and 46 zero edges, including the root. This checks combinatorics, not the quantum instrument theorem. Only necessity is used in Result 1: existence of a physical simulator implies a positive-flow solution. An infeasible necessary system suffices; the converse from finite constraints to universal equality is not required. See the expanded proof in the reproducibility archive.

### 4.2 Elimination of intermediate positive operators

Define from arbitrary positive terminal operators, recursively upward,

\[
S_h=\begin{cases}
\operatorname{Tr}_F W_h,& |h|=4,\\
\sum_{g\in\operatorname{child}(h)}\operatorname{Tr}_{I_{k+1}}R_g,& |h|=k<4,
\end{cases}
\quad R_h=\tfrac12\operatorname{Tr}_{O_k}S_h .
\tag{10}
\]

All recovered prefixes are positive, since partial traces, sums and positive scaling preserve positivity. Any valid flow necessarily has these recovered prefixes, by tracing (8) and (9) over the final slot output. Conversely, if the recovered prefixes satisfy the linear equations

\[
E_\emptyset(W)=\sum_{c\in\mathcal H_1}\operatorname{Tr}_{I_1}R_c=I_P,\qquad
E_h(W)=S_h-R_h\otimes I_{O_k}=0,
\tag{11}
\]

then they witness (7)–(9). Thus elimination neither relaxes nor strengthens the positive-flow conditions.

Taking traces of the flow equations gives

\[
\sum_{h\in\mathcal H_k}\operatorname{Tr}R_h=4\,2^{k-1},
\qquad \sum_{h\in\mathcal H_4}\operatorname{Tr}W_h=64.
\tag{12}
\]

Explicitly, summing the root equation gives trace 4, and summing each subsequent depth equation doubles the preceding total because \(\operatorname{Tr}I_{O_k}=2\). The final external trace doubles it once more, so the terminal total is \(4\cdot2^4=64\), not a sum of target-switch traces. There are 18 nonempty histories and 19 residual families including the root.

### 4.3 Simultaneous twirling

For \(G\in SU(2)\), simultaneous conjugation sends each unknown unitary to \(GUG^\dagger\) or \(GVG^\dagger\) and preserves its depolarized family. In convention (3) the slot Choi representation is \(\overline G\otimes G\). The dual representation on a chronological terminal is

\[
R_W(G)=(I_C\otimes\overline G)_P\otimes
\bigotimes_{k=1}^4 (G_{I_k}\otimes\overline G_{O_k})
\otimes(I_C\otimes G)_F.
\tag{13}
\]

The external output Choi action is the corresponding action on \(P,F\) alone. Local conjugation preserves the PSD cone; partial traces, sums and identity insertions in the flow commute with the appropriate conjugations. Moreover, the link uses transposed slot Choi matrices, so the slot conjugations cancel in the contraction and leave only the external Choi action. Equation (2) is equivariant because the ordered products of conjugated Kraus operators are conjugated ordered products.

For any universal exact simulator, average its complete tree over normalized Haar measure. Every rotated tree produces the target on the original input pair by equivariance and the assumed universal equality on the inverse-rotated pair. The averaged tree is therefore a valid invariant exact simulator. For an approximate simulator, unitary invariance and convexity of the diamond norm give a worst-case error for the average no greater than (4). Finite-dimensionality of the operator space ensures the averaged tree belongs to the closed convex positive-flow set.

The twirl is performed on the continuous promise before any finite pair constraints are imposed. We do not claim that the eight pairs constitute a Haar-invariant set, or that twirling preserves a minimax objective defined only on these pairs.

### 4.4 Schur decomposition

The two external target factors and eight slot factors in (13) give ten spins. The control factors transform trivially. Pseudoreality of the SU(2) fundamental representation, expressed by

\[
\epsilon\overline G\epsilon^\dagger=G,\quad
\epsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix},
\]

identifies the representation with \(I_4\otimes G^{\otimes 10}\). Coupling successive spins \(1/2\) gives spin \(j=0,\ldots,5\) with multiplicity

\[
m_j=\binom{10}{5-j}-\binom{10}{4-j}
\]

(with a negative lower binomial index interpreted as zero). By Schur's lemma each invariant terminal is unitarily equivalent to

\[
W_h\simeq\bigoplus_{j=0}^5 I_{2j+1}\otimes X_{h,j},
\qquad X_{h,j}\succeq0.
\tag{14}
\]

Each block has dimension \(4m_j\). Its physical trace contribution is \((2j+1)\operatorname{Tr}X_{h,j}\), while the optimization pairing is unweighted in the reduced coordinates.

| Spin \(j\) | Multiplicity | Block dimension | Hermitian coordinates per order |
|---:|---:|---:|---:|
| 0 | 42 | 168 | 28,224 |
| 1 | 90 | 360 | 129,600 |
| 2 | 75 | 300 | 90,000 |
| 3 | 35 | 140 | 19,600 |
| 4 | 9 | 36 | 1,296 |
| 5 | 1 | 4 | 16 |
| Total | | | 268,736 |

The full terminal Hilbert-space dimension is 4 (two external control factors) times 1024 (ten target spin factors), namely 4096. The six orders give 36 PSD blocks and 1,612,416 real Hermitian coordinates before affine constraints. The largest PSD block has dimension 360. Prefix operators at depth \(k\) contain \(2k\) target spins and one control; \(S_h\) has \(2k+1\) target spins and one control.

### 4.5 Reduced causal coefficients

A spin path records the successive doubled spins \(p_1=1,p_{k+1}=p_k\pm1\ge0\). Appending a spin defines the standard coupled basis. For a child doubled spin \(q\) and parent doubled spin \(p\), tracing the last spin maps a pair of multiplicity paths to their parent paths with coefficient \((q+1)/(p+1)\) when the parent spins agree. Appending identity has coefficient 1 in those entries. Other parent-spin cross terms vanish by equivariance and irreducible orthogonality.

To see the trace factor, expand the child spin vectors into a parent magnetic basis times the final qubit. By covariance the traced invariant matrix is scalar on the parent irrep. For a diagonal multiplicity matrix unit, trace preservation fixes the scalar to the child irrep dimension divided by the parent irrep dimension. For an off-diagonal multiplicity matrix unit with the same parent spin, the tensor-product coupling coefficients are independent of the earlier path, so the scalar is identical to the diagonal case. Inserting identity restricts to the corresponding child subspaces with coefficient 1 by orthonormality. These statements assume a common phase convention for the coupled bases, as explicitly specified and audited in Appendix A. Tracing the final control as well adds the usual diagonal control-index sum.

### 4.6 Finite necessary constraints

Let \(Q\) be the following ordered set of eight pairs of indices into the exact 60-element rotation inventory (Appendix A):

\[
Q=((0,0),(0,34),(3,3),(3,21),(11,5),(11,24),(19,14),(59,59)).
\]

For each pair \(i\) let \(S_i=J(\mathcal S(A_i,B_i))\) be the target Choi matrix and define
\[
L_i(X)=\sum_{h\in\mathcal H_4}\operatorname{Tr}_{\mathrm{slots}}\left[W_h(X)\,\widetilde Q_{h,i}^{\mathsf T}\right],
\]
where \(W_h(X)\) is the physical matrix obtained by undoing (14), \(Q_{h,i}\) is the chronological tensor product of the four inserted slot Choi matrices, and \(\widetilde Q_{h,i}^{\mathsf T}\) is the slot transpose tensored with the external identity and permuted into chronological axes. Section 5.3 specifies the reduced link adjoint. If a universal exact simulator exists, the twirled blocks necessarily satisfy

\[
X\succeq0,\quad E(X)=b_E,\quad
L_i(X)=S_i\ (i=1,\ldots,8),\quad
\sum_{h,j}(2j+1)\operatorname{Tr}X_{h,j}=64.
\tag{15}
\]

Here \(b_E\) is the root identity and zero at all other histories. No converse from the eight pairs to universal equality is needed. Each pair is a member of the promised family; a rigorous infeasibility witness suffices for this necessary system. In fact the archived selection is deterministic, not optimized over pairs.

### 4.7 Pair provenance and sensitivity

The exact 60-element rotation group acts on ordered pairs by simultaneous conjugation. Traverse the 3,600 ordered pairs lexicographically, retaining the first representative of each previously uncovered orbit. Burnside's formula gives \((3600+15\cdot16+20\cdot9+24\cdot25)/60=77\) orbits. Their sizes are distributed as follows: one orbit of size 1, twelve of size 12, five of size 15, four of size 20 and fifty-five of size 60. For a prescribed count \(n\ge2\), the original selection uses integer linspace indices \(\lfloor76k/(n-1)\rfloor\), \(0\le k<n\). For eight pairs these are 0,10,21,32,43,54,65,76. This selection is fixed before the numerical search; changing the optimizer seed alone cannot change it. The count was a computational-budget choice, not a proven minimum.

| Pair | Orbit size | Orders of rotations | Commute as channels? |
|---|---:|---|---|
| (0,0) | 15 | 2,2 | Yes |
| (0,34) | 60 | 2,3 | No |
| (3,3) | 20 | 3,3 | Yes |
| (3,21) | 60 | 3,5 | No |
| (11,5) | 60 | 5,3 | No |
| (11,24) | 60 | 5,5 | No |
| (19,14) | 12 | 5,5 | Yes |
| (59,59) | 1 | 1,1 | Yes |

The table refers to rotation orders and commutation, not the order of oracle calls. Three pairs have equal channels; only (59,59) contains the identity rotation. Its channels are nevertheless half-depolarized.

The S8.3 audit reproduces the deterministic 4/6/8/10-count selections. These generally are not nested. A separate fixed-witness sensitivity experiment retains \(z\) and the original \(Y_i\) for each tested subset, removes the omitted terms and proposes a new dyadic shift near \((\beta_I^{\rm upper}+10^{-6})/64\). The baseline reproduces 36/36 positive blocks. All eight leave-one-out subsets, one four-pair subset (positions 0,2,4,7), and one six-pair subset (0,1,2,4,5,7) are inconclusive at the first block (AABB, spin zero, dimension 168). The worker stops those cases immediately. No new optimization was performed. This is a sensitivity result for fixed multipliers and the tested shifts, not a feasibility result, necessity of each pair, or minimum-cardinality proof. Nor does it compare optimized margins at different counts; such margins are not inherently comparable under rescaling. The exact audit and reports are archived as the S8.3 artifacts in the supplement.

## 5. Dual separation certificate

For Hermitian reduced causal multipliers \(z\) and external Choi multipliers \(Y_i\), define

\[
H=E^*z+\sum_i L_i^*Y_i,\qquad
\beta=\langle z,b_E\rangle+\sum_i\langle Y_i,S_i\rangle.
\tag{16}
\]

Suppose a scalar \(t\) satisfies

\[
H_{h,j}-t(2j+1)I\succeq0\quad\text{for all }h,j,\qquad
\Delta=64t-\beta>0.
\tag{17}
\]

For any solution of (15), the pairing with \(X\succeq0\) gives

\[
\beta=\langle H,X\rangle\ge
t\sum_{h,j}(2j+1)\operatorname{Tr}X_{h,j}=64t>\beta,
\]

a contradiction. This elementary inequality is the certificate acceptance condition, not a floating-point solver's infeasibility status.

### 5.1 Candidate construction

The archive contains an initial bounded numerical dual search, a continuation and a final dual refinement holding the switch multipliers fixed. The final numerical raw separation was approximately 0.002; this value is only a candidate, not a rigorous lower bound. Acceptance instead uses exact dyadic interpretations of the final archived binary64 entries, their algebraic Hermitian parts, and the common exact shift

\[
t=-294628837633219/2^{55}.
\tag{18}
\]

The negative sign of \(t\) has no physical significance: \(t\) is a scalar bound on the weighted dual matrix floor, and \(\beta\) is more negative than \(64t\). Only their strict separating inequality matters. Candidate discovery is logically separate from certificate verification. The verifier does not need to reproduce the optimization trajectory. Negative or inconclusive numerical runs are not evidence for feasibility.

### 5.2 Causal adjoint

Let \(T_I,T_O,T_F\) denote the appropriate last-input, last-output and final-external partial traces, and \(J_O\) denote insertion of the last output identity. Differentiating the linear recursion (10) and collecting pairings through each ancestor gives

\[
G_\emptyset=z_\emptyset,\qquad
P_h=T_I^*G_{\operatorname{parent}(h)}-J_O^*z_h,
\qquad G_h=z_h+\tfrac12 T_O^*P_h .
\tag{19}
\]

For a terminal \(h\), \((E^*z)_h=T_F^*G_h\). This follows because the recovered prefix contributes to its own residual and to the residual of its parent; the factor one half is the recovery coefficient in (10). The root constant is paired once in \(\beta\), not once per branch.

An alternative evaluation follows a single terminal path. Writing \(T_n\) for the last-spin trace from \(n\) to \(n-1\), and \(I_n\) for identity insertion from \(n-1\) to \(n\), define for \(k=1,\ldots,4\)

\[
D_1=T_2^*z_\emptyset-I_3^*z_{h[:1]},\qquad
D_k=T_{2k}^*z_{h[:k-1]}-I_{2k+1}^*z_{h[:k]}
+\tfrac12 T_{2k}^*T_{2k-1}^*D_{k-1}\ (k>1).
\tag{20}
\]

The terminal causal contribution is \(T_F^*(z_h+\tfrac12 T_9^*D_4)\), obtained by substituting (19) recursively. For equivalence, substitute \(G_{h[:k-1]}=z_{h[:k-1]}+\frac12T_{2k-1}^*P_{h[:k-1]}\) into the next \(P\) equation. The base is \(P_{h[:1]}=D_1\); induction gives \(P_{h[:k]}=D_k\). Applying the final trace adjoint gives the stated terminal formula. The code paths use these assemblies and different coefficient constructions.

### 5.3 Link adjoint

Let \(Q_{h,i}\) be the chronological product of the four input-output Choi matrices for the pair \(i\), in the order specified by \(h\). In the physical basis the link is obtained by tracing over the slot axes after multiplying by \(Q_{h,i}^{\mathsf T}\), with the external axes unchanged. The unweighted reduced link adjoint is the compression of the appropriately permuted matrix \(Y_i\otimes Q_{h,i}^{\mathsf T}\) onto the multiplicity space, summed over all magnetic weights.

For fixed \(j,m\), let \(F_m\) be the real matrix formed by packing physical coupled columns into slot rows and columns indexed by the external target input-output pair and multiplicity path. Then the slot-projected coefficient matrix is

\[
G_{h,i,j}=\sum_m F_m^\dagger Q_{h,i}^{\mathsf T}F_m .
\tag{21}
\]

Grouping its entries by target pairs \(p,q\in\{0,1,2,3\}\), and control pairs \(c,d\in\{0,1,2,3\}\), the resulting adjoint entry is

\[
(L_i^*Y_i)_{h,j}[c,a;d,b]
=\sum_{p,q}Y_i[\iota(c,p),\iota(d,q)]\,
G_{h,i,j}[p,a;q,b],
\quad \iota(c,p)=8\lfloor c/2\rfloor+4\lfloor p/2\rfloor+2(c\bmod2)+(p\bmod2).
\tag{22}
\]

This indexing corresponds to the external order \(C_{\rm in},T_{\rm in},C_{\rm out},T_{\rm out}\). For example \(c=2,p=1\) represents bits \((1,0,0,1)\) and index 9. The sum is over every physical magnetic weight \(m=-j,-j+1,\ldots,j\) (equivalently doubled weights \(-2j,-2j+2,\ldots,2j\)). The sum over magnetic weights is essential: a reduced block represents repeated copies on an irrep, not a normalized magnetic average.

## 6. Rigorous computational verification

All exact rotation coefficients lie in \(\mathbb Q(\sqrt5)\); normalized spin and Kraus coefficients are evaluated by ball arithmetic. Every stored floating-point multiplier and every numerical congruence proposal is interpreted as an exact dyadic number. Operations on these inputs yield outward enclosures of the intended exact matrices. For these two ball-arithmetic code paths the proof relies on the mathematical reductions, correct software implementation and the enclosure guarantees of FLINT/Arb [8]. A separate integer arithmetic path is described below.

The original implementation reconstructs coupled columns by Clebsch–Gordan recursion, causal traces by irrep ratios, target Choi matrices by bilinear contraction, and link adjoints by blockwise contraction. It proposes congruence matrices from numerical eigensystems. Strict diagonal dominance of the interval-enclosed Hermitian congruence certifies positive definiteness, hence invertibility of the square congruence and positivity of the shifted matrix itself.

The alternative implementation constructs coupled columns by highest-weight vectors and total lowering, evaluates trace and identity coefficients by tensor-product overlaps, evaluates each leaf adjoint using (20), builds the switch using Kraus products, and contracts the external link weights using flattened multiplicity pairs. Its distinct positivity criterion starts with a numerical midpoint Cholesky proposal \(U=(L^\dagger)^{-1}\). For each shifted matrix \(A=H_{h,j}-t(2j+1)I\), it encloses

\[
C=U^\dagger A U,\qquad
\|C-I\|_F^2\le u<1.
\tag{23}
\]

Because the operator norm is at most the Frobenius norm, \(C\succ0\). Since \(U\) is square, positivity of \(C\) implies that \(U\) is invertible, and hence \(A\succ0\). Neither the accuracy of Cholesky nor floating-point eigenvalues is used as an acceptance criterion. A failed proposal can only result in an inconclusive verification.

For the alternative construction, the five channel Kraus matrices are

\[
U/\sqrt2,\ I/\sqrt8,\ X/\sqrt8,\ Y/\sqrt8,\ Z/\sqrt8.
\tag{24}
\]

The Pauli twirl realizes complete depolarization, so these Kraus matrices give (1) at half noise. All 25 coherent products in (2) are retained. This reconstructs the target via a different algebraic expression rather than replacing it by a dephased switch.

### 6.1 Internal reproduction and archived results

The original Phase 6 and Phase 7 results remain in the archive. The S8.1 reproduction package records dependency versions, numerical library configuration, logs, test XML, exact margin checks and a file manifest. The original 96- and 160-bit computations were rerun, and the alternative 96-bit computation was completed after a documented interrupted-run recovery. All three reruns reproduced the corresponding archived exact margin and passed all 36 sectors.

| Reproduction path | Precision | Positive blocks | Wall time (s) | Peak sampled RSS (MiB) |
|---|---:|---:|---:|---:|
| Original ball | 96 bits | 36/36 | 231.11 | 1075.91 |
| Original ball | 160 bits | 36/36 | 336.03 | 1107.25 |
| Alternative ball | 96 bits | 36/36 | 227.21 | 520.41 |
| Integer coefficient + integer PSD | 80-bit coefficient grid | 36/36 | 888.68 | 274.72 |

These are recorded operator measurements with archived worker logs and monitors, not a controlled benchmark. The watchdog samples RSS and is not a hard memory limit. No optimizer ran in these verification jobs. Failure to finish or certify is inconclusive.

The smaller of the two archived 96-bit lower margin endpoints is

\[
\Delta_{\min}=\frac{79228162514249606251798869}{2^{96}}
> \frac{999}{10^6}.
\tag{25}
\]

All shifted matrices were proved positive definite via congruence; the reported congruence gaps are not eigenvalue lower bounds in the original coordinates. The original and reference ball paths use the same exact witness, rotation inventory, model and FLINT/Arb. Their checks provide internal redundancy rather than external replication.

Component-level comparison audits cover 36 leaf-path blocks (1,612,416 entries), 2,796,200 coupled-column coordinates including implicit common zeros, 2,046 column norms, 13,608 trace and 13,608 identity coefficients, 6,830 sampled incompatible-parent overlaps, 324,068 causal fixture entries, 160 channel Choi entries, 2,048 switch target entries and 12,899,328 link-adjoint entries across 288 pair-sector combinations. Intersecting enclosures are a consistency check, not a proof of exact equality by themselves. Orthogonality follows from the mathematical coupled basis; full ten-spin Gram enumeration is not claimed. The historical phase-alignment failure and retry remain archived.

The earlier full-suite count was 863 passes and three skips; the 45 Phase 7 and 15 operational-bound tests were targeted later runs. The fresh S8.1 suite collected 939 tests (936 passed, three historical optional-backend skips, zero failures/errors) on commit 68b41692ac87fb0687886591d604c07ef1eef4a6. Recovery on commit 4e57c808003494ad9b31bf63055d13eecef34156 reused the checked suite and ran 15 recovery tests. S8.2, S8.3, S8.4a and S8.4b respectively add targeted runs of 14, 15, 21 and 16 passing tests. The final S8.5 consolidated suite, executed on commit `5a8a4ba14f69bd7f173ce92235fd3d539731441e`, collected 1,007 tests: 1,004 passed, three historical optional-backend tests were skipped, and no failures or errors occurred (164.05 s). The S8.5 audit confirms all 1,007 archived test identities, unchanged proof and test sources, and no unexpected skips. Three CVXPY warnings were recorded, including one about numerical solver accuracy; these do not constitute rigorous certificate acceptance criteria. The test XML, log, environment package inventory and audit are archived in `evidence/s805-final-suite/`. The original historical environment was not retrospectively recovered; the fresh environment is recorded, including its dependency versions.

### 6.2 Integer arithmetic acceptance and reconstruction

S8.4a exports 36 shifted Hermitian matrix enclosures from the alternative ball path on a 44-bit dyadic grid. Its standalone positivity verifier imports no FLINT. S8.4b separately reconstructs the coefficients and RHS using an 80-bit fixed grid with Python integers and overflow-bounded NumPy integer products, then uses the same integer positivity verifier. This latter path explicitly blocks FLINT imports and uses the archived binary64 witness interpreted as exact dyadics. It shares the exact rotation implementation and mathematical conventions, not the FLINT coefficient arithmetic.

For a complex array let the midpoint be \((R+iI)/s\), \(s=2^{80}\), and a uniform per-entry complex L1 error be \(e/s\). Rational division rounds outward; a square root of a nonnegative rational \(p/q\) uses \(\operatorname{isqrt}(\lfloor ps^2/q\rfloor)\), giving a one-grid-unit enclosure unless exact. For two matrices with integer midpoint entry magnitude bounds \(M,N\), errors \(e,f\), and inner dimension \(k\), the product error in grid units is bounded by

\[
\left\lceil k(Mf+Ne+ef)/s\right\rceil+2.
\tag{23a}
\]

The last two units cover rounding of both midpoint components. Addition, real rational scaling, conjugation, reindexing and summation propagate the bounds by elementary triangle inequalities. Complex products use exact Gaussian-integer operations; signed base-\(2^{26}\) limbs guarantee every int64 dot-product partial sum fits because \(360(2^{26}-1)^2<2^{63}-1\). Python integers recombine the limbs. The reconstruction uses exact signed square roots of rational CG products, the rational causal transfers in Section 4.5, direct channel Choi construction and bilinear switch contraction. Its basis uses the same phase convention as Appendix A.

For the final Hermitian enclosure write \(A=2^{-44}(R+iI+D)\), with entrywise \(|\Re D_{ij}|+|\Im D_{ij}|\le E_{ij}\). Propose a square Gaussian-integer preconditioner \(P\) via a rounded Cholesky inverse on a 36-bit grid; let \(Q=2^{-36}P\), \(N_0=2^{116}\), and define the integer row-sum bound \(\rho(M)=\max_i\sum_j(|\Re M_{ij}|+|\Im M_{ij}|)\). Then

\[
\|Q^\dagger A Q-I\|_{\mathrm{op}}\le
\frac{\rho(P^\dagger(R+iI)P-N_0 I)+\rho(P^\dagger)\rho(E)\rho(P)}{N_0}.
\tag{23b}
\]

The inequality uses Hermiticity and submultiplicativity of the induced infinity norm. A strictly smaller numerator than \(N_0\) proves positive definiteness of the congruence, invertibility of \(Q\) and positivity of \(A\). No floating-point residual or eigenvalue is an acceptance gate.

S8.4a passes all 36 sectors conditional on the FLINT-produced enclosures. S8.4b reconstructs and passes all 36 without FLINT and reports the exact separation lower bound

\[
\Delta_{\rm int}=\frac{1208925819614404382455}{1208925819614629174706176}
>999/10^6.
\tag{25a}
\]

Its maximum total congruence error bound is approximately \(2.8626764\times10^{-5}\), occurring at BBAA, spin one. All six ABAB partial-run sector reports match the complete run. The same norm-sum bound in Section 7 gives \(B_{\rm int}=\Delta_{\rm int}/(8(51837/125000))\), approximately the same as \(B\) but slightly smaller in exact arithmetic. We retain \(B\) as the strongest archived bound. The integer run is an alternative arithmetic reconstruction of the same certificate, not an independent theorem or external verification. The remaining trust base includes the analytic reductions, exact rotation code, witness decoding and Python/NumPy integer semantics; no formal machine-checked proof is asserted.

**Proof of Result 1.** Sections 4.1–4.6 map any universal simulator to a solution of (15). The archived ball calculations verify (17) with (18) and (25); the integer reconstruction also verifies (17) with (18) and (25a). The dual inequality in Section 5 excludes the necessary system and therefore the universal simulator under the stated assumptions.

### 6.3 Original-coordinate spectral slack and controlled perturbations

The congruence residual is dimensionless and is compared with one, not with the operational error bound (5). Let \(A_{h,j}=H_{h,j}-t w_j I\), \(w_j=2j+1\), and let \(Q=P/2^{36}\) be an exact Gaussian-integer preconditioner after scaling. If the integer gate certifies \(\|Q^\dagger A_{h,j}Q-I\|_{\rm op}\le u<1\), then \(Q^\dagger A_{h,j}Q\succeq(1-u)I\). A singular square \(Q\) would annihilate a nonzero vector, contradicting strict positivity; invertibility follows without a separate determinant test. For \(x=Qv\),

\[
x^\dagger A_{h,j}x\ge (1-u)\|v\|^2\ge
\frac{1-u}{\|Q\|_{\rm op}^2}\|x\|^2.
\]

The induced norm inequality gives \(\|Q\|_{\rm op}^2\le q_2=\rho(P)\rho(P^\dagger)/2^{72}\), with \(\rho\) the integer row-sum bound in Section 6.2. Hence \(\ell_{h,j}=(1-u)/q_2\) is an exact lower bound in the original reduced coordinates. Replaying the positivity gate on all 36 pinned S8.4b enclosures with fresh proposals gives

\[
\mu=\min_{h,j}\ell_{h,j}/w_j
=\frac{3322974860722529146439829928390649}{8777029500849526996097864511505249075200}
\approx 3.7859903062\times10^{-7}.
\]

The limiting sector is BBAA, \(j=1\), dimension 360. In particular \(H_{h,j}\succeq(t+\mu)w_j I\).

Suppose Hermitian perturbations of the assembled dual blocks satisfy \(\|D_{h,j}\|_{\rm op}\le\alpha w_j\) and the scalar RHS \(\beta\) increases by at most \(b\ge0\). Assuming the same PSD variables, trace normalization and pairing, the shifted blocks remain PSD at \(t'=t-\max(0,\alpha-\mu)\). Their separation is at least

\[
\Delta_{\rm int}-64\max(0,\alpha-\mu)-b,
\]

where \(\Delta_{\rm int}=1208925819614404382455/1208925819614629174706176\) is the S8.4b margin lower bound. Strict positivity is sufficient. At fixed shift, \(\alpha\le\mu\) and \(b<\Delta_{\rm int}\) suffice. For uniform Hermitian entrywise perturbations bounded in \(|\Re D_{ij}|+|\Im D_{ij}|\) by \(\delta\), the maximum dimension-to-weight ratio is 168, so \(\delta\le\mu/168\) suffices at fixed shift. These are bounds on assembled blocks, not raw physical channel coefficients.

S8.6d adds exact dyadic Hermitian perturbations with negative diagonals and disjoint complex off-diagonal pairs to every archived block, preserving its enclosure radius. Both predetermined cases pass all 36 exact positivity gates:

| Case | Weighted perturbation budget | Synthetic RHS increase | Retained separation lower bound | Largest congruence residual upper |
|---|---:|---:|---:|---:|
| Fixed shift | 1.8929952e-7 | 0.000500 | 0.000500 | 2.878887e-5 |
| Adjusted shift | 8.1910991e-6 | 0.000250 | 0.0002439424 | 2.329289e-5 |

Displayed decimals are approximate; the reports contain exact rational endpoints. The adjusted shift is rounded upward in downward-shift magnitude on grid \(2^{-44}\), with extra \(\mu/4\) slack. The singular-proposal and negative-diagonal controls are inconclusive at the gate (not accepted); the malformed non-Hermitian enclosure raises an input-validation error. The negative diagonal separately proves nonpositivity for that control. No optimizer or new coefficient reconstruction ran. The RHS increase is synthetic, not derived from an oracle perturbation. These experiments validate the specified perturbation directions and the exact gate; they do not exclude arbitrary unmodelled systematic errors, prove a new physical-channel claim or constitute external replication.

## 7. Operational error bound

For a deterministic simulator, twirl the tree as in Section 4.3. Let \(X\) be its reduced PSD terminal blocks and \(\overline{\mathcal C}\) its output map. The causal equations and weighted trace constraint are exact even if the target links are approximate. Applying (17) gives

\[
\sum_i\langle Y_i,L_i(X)-S_i\rangle
=\langle H,X\rangle-\beta\ge\Delta_{\min}.
\tag{26}
\]

Using the trace/operator-norm inequality and unnormalized Choi convention, for any pair \(i\),

\[
|\langle Y_i,L_i(X)-S_i\rangle|
\le \|Y_i\|_\infty\,\|J(\overline{\mathcal C}_i-\mathcal S_i)\|_1
\le 8\|Y_i\|_F\, e_{1/2,1/2}(\mathcal C).
\tag{27}
\]

Indeed, the normalized maximally entangled state on the four-dimensional input and a reference yields \(J/4\); its trace norm is bounded by the diamond norm, and (4) includes a factor one half. The twirl cannot increase the continuous worst-case error. Summation gives

\[
e_{1/2,1/2}(\mathcal C)
\ge\frac{\Delta_{\min}}{8\sum_i\|Y_i\|_F}.
\tag{28}
\]

The exact rational audit interprets the archived binary64 entries as dyadics, Hermitianizes algebraically, and computes each squared Frobenius norm \(q_i\) exactly. For \(D=10^6\), define \(u_i=(\lfloor D\sqrt{q_i}\rfloor+1)/D\). Integer square roots suffice; the strict inequality \(u_i^2>q_i\) is verified.

| Pair | Rational upper bound \(u_i\) |
|---|---:|
| (0,0) | 1487/31250 |
| (0,34) | 63759/1000000 |
| (3,3) | 45109/1000000 |
| (3,21) | 27477/500000 |
| (11,5) | 17727/250000 |
| (11,24) | 30793/500000 |
| (19,14) | 1539/31250 |
| (59,59) | 5387/250000 |
| Sum | 51837/125000 |

Substitution of the rational upper sum and (25) into (28) gives exactly \(B\) in (5). This proves Result 2. Rescaling all multipliers \(z,Y_i\) and \(t\) by a common positive factor rescales both \(\Delta\) and the exact norm denominator by that factor; their ratio is invariant (a rounded numerical upper bound may introduce slack). Hence raw margin magnitude is not a scale-independent measure of physical significance. This quantity is a guaranteed lower bound on worst-case half-diamond distance, not the optimal attainable error, a failure probability measured on hardware, or the normalized dual objective. We do not claim that the eight pairs alone are a hard set for arbitrary noncovariant simulators.

## 8. Local noise stability and constructive upper bound

### 8.1 Exact channel distance

Write \(d(\Phi,\Psi)=\frac12\|\Phi-\Psi\|_\diamond\). By unitary invariance \(d(\operatorname{Ad}_U,\mathcal D)=d(\operatorname{Id},\mathcal D)\). The Pauli mixture \(\mathcal D=\frac14\sum_{P=I,X,Y,Z}\operatorname{Ad}_P\) gives the upper bound \(3/4\) by the triangle inequality. On the normalized maximally entangled state, the identity output is a pure Bell projector and the depolarized output is \(I_4/4\); the difference has eigenvalues \(3/4,-1/4,-1/4,-1/4\). The lower bound matches. Thus

\[
d(A_{\eta,U},A_{\eta',U})=\tfrac34|\eta-\eta'|,
\qquad d(B_{\lambda,V},B_{\lambda',V})=\tfrac34|\lambda-\lambda'|.
\tag{29}
\]

### 8.2 Adaptive hybrid and fixed-slot switch contraction

Pad every branch to exactly two calls of each type as in Section 4.1. Fix \(B\). The complete instrument tree can be organized into three CPTP stages: all operations before the first A call, all operations between the first and second A calls, and all operations following the second A call. Keep the full classical history and quantum memory; route the designated A input into a common qubit interface. Each stage is a sum of complete instrument branches and is trace preserving, including when some intervening B calls are absent. Every padded branch reaches the two designated A occurrences. The known operations and B calls define these stages independently of A. Therefore replacing first one A occurrence and then the other bounds the output half-diamond difference by \(2d(A,A')\), using diamond contractivity of CPTP pre/post-processing with memory. This grouping does not require a common chronological time for an A call or identical outcomes in the two runs. Repeat with A fixed and replace B by B'. The total is at most \(2d(A,A')+2d(B,B')\).

For the switch with B fixed choose a Stinespring isometry of B and a unitary extension \(V_B\) with a common initialized environment. Apply controlled \(V_B\) before the single A slot on control 1, and after that slot on control 0, then trace out the environment. Both branches use the same environment; expanding Kraus indices yields exactly (2). This is a CPTP pre/post-processing realization of the one-slot map taking A to the switch, hence the difference on two A inputs is bounded by \(d(A,A')\), including external reference. Interchanging A and B gives the corresponding bound for B. Telescoping the two arguments yields \(d(\mathcal S(A,B),\mathcal S(A',B'))\le d(A,A')+d(B,B')\).

At fixed unitary components, apply both estimates and (29) in the triangle inequality between the simulator and switch outputs:

\[
e_{1/2,1/2}(\mathcal C)\le e_{\eta,\lambda}(\mathcal C)+\tfrac94(a+b).
\tag{30}
\]

Here the strategy designed for the perturbed promise is evaluated at the center with every internal operation unchanged, including its known parameter-dependent choices. It remains an admissible deterministic strategy at the center, so Result 2 bounds the left-hand side. Taking the infimum proves (6). The chosen closed radius \(1/20000\) is a simple rational strictly below \(2B/9\), not an optimized radius or a phase boundary. The guaranteed region is small in absolute physical noise units; no experimental robustness or monotonicity is claimed.

### 8.3 Explicit dephased-control strategy

Measure the control in its computational basis, perform A then B for outcome 0 or B then A for outcome 1, and return the recorded control. This uses one call to each box and realizes the exact switch followed by control dephasing. For an input density operator including a reference, write its control off-diagonal block as \(X\). Positivity of the block matrix gives \(X=\sqrt{P}K\sqrt{Q}\) for a contraction \(K\), with \(\operatorname{Tr}P+\operatorname{Tr}Q=1\). Thus \(\|X\|_1\le\sqrt{\operatorname{Tr}P\operatorname{Tr}Q}\le1/2\).

The difference between the target and simulator consists solely of the off-diagonal blocks \((M_{A,B}\otimes\operatorname{Id})(X)\) and their adjoints, where

\[
M_{A,B}(X)=\sum_{i,k} b_k a_i X b_k^\dagger a_i^\dagger .
\]

This map is bilinear in channel Choi data. For unitary components U,V and D the four component maps are

\[
\begin{aligned}
M_{U,V}(X)&=VU X(UV)^\dagger,\\
M_{U,D}(X)&=\operatorname{Tr}(UX)U^\dagger/2,\\
M_{D,V}(X)&=V\operatorname{Tr}(XV^\dagger)/2,\\
M_{D,D}(X)&=X/4 .
\end{aligned}
\tag{30a}
\]

These identities follow by inserting the depolarizing Kraus matrices \(E_{ij}/\sqrt2\) and using \(\sum_{ij}E_{ij}ZE_{ji}=\operatorname{Tr}(Z)I\). For the last identity the surviving matrix units give \(\sum_{i,j}E_{jj}XE_{ii}/4=X/4\). The first three maps have completely bounded trace norm at most one by unitary invariance, partial-trace contractivity and normalized identity tensoring; the fourth has norm \(1/4\). Consequently \(\|M_{A,B}\|_\diamond\le1-3\eta\lambda/4\). The difference is Hermiticity-preserving, so its diamond norm can be evaluated on density inputs including a reference. The off-diagonal Hermitian block matrix has trace norm twice that of its off-diagonal block. Hence the strategy's worst-case half-diamond error is at most \(\frac12(1-3\eta\lambda/4)\).

Equality is attained at U=V=I on a plus-control product with any target density: the off-diagonal output is a positive mixture of the identity and depolarizing maps with total trace weight \(1-3\eta\lambda/4\), times the input off-diagonal weight \(1/2\). This proves Proposition 4. At the central promise the interval \([B,13/32]\) is wide; the upper and lower bounds differ by more than three orders of magnitude. No tightness is claimed, and even at complete depolarization the dephased strategy need not be optimal because the channels are then known. The lower bound is theoretically significant as a strict obstruction but by itself supplies no practical experimental separation at a given noise level.

## 9. Relation to prior work

The arbitrary-channel obstruction with the same finite query budget [4] does not alone imply Result 1, since a simulator valid on our promise is not required to simulate arbitrary channels. The recent general-channel finite-budget no-go preprints [5,6] use, in their general-channel reductions, mixtures involving the identity channel. A promised half-depolarized unitary has Bloch matrix \(T=R/2\) with \(R\in SO(3)\), and consequently \(T^{\mathsf T}T=I_3/4\). Such identity mixtures need not preserve that promise. The polynomial

\[
\|T\|_F^2-3/4
\tag{31}
\]

vanishes on the promise but not, for example, at the completely depolarizing channel. The latter is a convex combination of four promised channels with Pauli unitary components. Because the two repeated uses give a polynomial of degree at most two in each channel separately, a linear span or convex hull argument by itself cannot extend equality to all such mixtures.

This observation identifies a specific obstacle to directly reusing general-channel arguments; it does not prove that no indirect reduction of this problem to prior results exists. Recent asymptotic approximate-simulation lower bounds [6,7] concern different families or scaling regimes and do not by their stated scope directly provide the explicit qubit bound (5). Work on energetically constrained switch implementations [9] concerns distinct implementation assumptions. The fixed noise promise has full-rank Choi spectrum \((5/4,1/4,1/4,1/4)\), but full rank alone does not imply non-simulability: if both channels are completely depolarizing, they are known and their switch can be implemented directly.

For an explicit counterexample to preservation of the promise by identity mixing, use a half-depolarized identity rotation with \(T=I/2\). Mixing it with the identity channel with weight \(s>0\) gives \(T'=(1+s)I/2\), whose Gram matrix differs from \(I/4\). More generally an affine mixture of \(R/2\) and \(I\) need not have equal singular values. Cheng [5] (v1, Theorem S2.7 and Section S2.B) and Li [6] (v1, Section 3.1 and Lemma 6) use identity mixtures in a larger oracle domain; applicability to our promise cannot simply be assumed. A dilation or purification reduction would require an allowed way to acquire the relevant channel access; the availability of an abstract Stinespring dilation does not supply its environment to the black-box simulator. We have not excluded such indirect reductions. For the orientation-preserving scaled-rotation Bloch subfamily \(T=\sqrt c R\) with \(0\le c\le1\), the noise is \(\eta=1-\sqrt c\); (6) applies locally near \(c=1/4\) with the analogous parameter for the second box. The Gram condition alone also permits orientation-reversing matrices where CPTP, which are not the stated promise. No global statement for small \(c\) follows.

The literature comparison is targeted through 25 November 2026, not exhaustive. No prior result with the complete combination of the specified promise, coherent interface, QC-CC budget and quantitative bound has been identified in the reviewed sources. An indirect derivation or unreviewed prior work remains possible. The November preprints are identified as preprints, not peer-reviewed results.

### 9.1 Algebraic and physical obstructions to generic transfer

Let \(P_r=\{rR:R\in SO(3)\}\), \(r=1/2\) at the central promise. The coefficient-extraction arguments of [5] (Section S2.B, Corollary S2.2 and Theorem S2.7) and [6] (Lemma 6 and Proposition 7) use simultaneous identity mixtures in repeated slots. Exactness along those mixtures is not implied here. In fact, for distinct \(T_0,T_1\in P_r\),

\[
\|(1-x)T_0+xT_1\|_F^2=3r^2-x(1-x)\|T_0-T_1\|_F^2,
\]

so no nonconstant affine segment is contained in \(P_r\). Replacing the identity by a different promised channel does not supply the missing affine path.

**Quadratic restriction lemma.** For \(r>0\), the real polynomials of total degree at most two in the nine entries of \(T\) have dimension 55; their restrictions to \(P_r\) have dimension 35. To see this, use quaternion coordinates \(q=(w,x,y,z)\), \(N=\sum q_i^2\), and the homogeneous quadratic rotation numerator \(M(q)=NR(q)\). The ten quadratics \(N,M_{ij}\) form a basis of homogeneous quadratics: diagonal combinations recover the four squares and symmetric/antisymmetric combinations recover the six cross products. Substitution \(T=rM/N\) and multiplication by \(N^2\) maps the degree-at-most-two space onto the homogeneous quartics in four variables (products of quadratics span these quartics). A quartic vanishing for every nonzero real quaternion is zero. Thus the rank is \(\binom73=35\), and the kernel has dimension 20. The eleven independent equations from \(T^\mathsf{T}T=TT^\mathsf{T}=r^2I\) (one shared trace relation) and the nine cofactor equations \(\operatorname{cof}(T)=rT\) form a basis: the Gram off-diagonal monomials are distinct, the diagonal equations have only the shared trace dependence, and the cofactor equations have independent linear parts. For two independent boxes the bidegree-at-most-(2,2) restriction is the tensor product of these maps, with domain dimension 3025, rank 1225 and kernel dimension 1800. Exact rational elimination verifies these counts at \(r=1/2\) in S8.6c.

**Physical counterexample to generic extension.** With two independent uses prepare two normalized Choi states \(\rho_J=J/2\), and measure SWAP on them. For a unital qubit channel Pauli orthogonality gives \(\operatorname{Tr}\rho_J^2=(1+\|T\|_F^2)/4\), so the symmetric outcome has probability \((1+\operatorname{Tr}\rho_J^2)/2\). This is \(23/32\) everywhere on \(P_{1/2}\), but \(5/8\) at complete depolarization. A constant classical-output procedure with probability \(23/32\) agrees everywhere on the promise and differs by \(3/32\) at depolarization. These are physical deterministic procedures, not switch simulators. Consequently even physical finite-query output maps need not be uniquely determined off this promise.

**Finite-query encoding rigidity lemma.** Let a fixed deterministic bounded-query circuit take an input channel (or tuple of channels) from a convex domain and return an unflagged channel in \(P_r\) for a fixed \(r>0\). It must be constant on that domain. Along any affine path between two inputs, the output Choi entries and real Bloch entries \(t_{ij}(s)\) are polynomials in the path parameter \(s\), by slot multilinearity and summation of classical branches. The unconditional output satisfies \(\sum_{ij}t_{ij}(s)^2=3r^2\) on an interval, hence identically as a real polynomial. If their maximal degree were \(m>0\), the coefficient of \(s^{2m}\) would be the positive sum of squares of the degree-\(m\) leading coefficients. Contradiction. The Bloch entries are constant; unitality and trace preservation fix the remaining entries. Arbitrary endpoints give the claim. This argument rules out a nonconstant standalone deterministic finite-query encoding of arbitrary channels into the unflagged promise, but does not rule out postselected or flagged encoders, retained side information, or a decoder with extra original-oracle access. It is not itself a proof of switch non-simulability.

These results block specified transfer routes, not every possible switch-specific indirect reduction. Their own priority is not established. The S8.6c document records the targeted prior-art comparison and additional support argument for exact noise inversion. We make no claim that the general-channel results are incorrect or that our restricted result supersedes them.

## 10. Limitations and future directions

The result is confined to deterministic, memoryless black-box qubit channels, the full coherent control-target interface, and the budget (2,2). It does not address arbitrary query counts for this promise, heralded simulation, a simulator with access to the channels' environments, correlated repeated uses, or a fixed-control/measurement-only target. It establishes no optimal diamond error or global noise phase boundary. The certified local square is small; extending it requires a stronger witness or new analysis. No optimized pair selection or proof of minimal cardinality is supplied.

The proof is computer-assisted and depends on the QC-CC characterization, the chronological quotient, covariance, correct Schur and link coefficients and outward arithmetic. The integer path removes FLINT from its reconstruction and acceptance gates but shares the model, witness and rotation source. The code comparisons and regression tests support, but do not substitute for, the analytic justification. A formal machine-checked proof (a separate planned Lean 4 effort, not a completed validation), independently generated rotation inventory, external reproduction, or a simpler analytic obstruction would strengthen confidence. External specialists should review the model, reductions, dual inequality, operational corollary and possible prior-art implications. No physical quantum device was used; the calculation was performed on a conventional computer. The result concerns the mathematical capabilities of oracle circuits, not the ability of classical computers to numerically simulate known small quantum systems.

## 11. Conclusion

Under the specified oracle model and mathematical reductions, the archived dual witness excludes exact deterministic classically controlled simulation of the coherent quantum switch using two calls per half-depolarized unknown qubit channel. Internal ball and integer coefficient reconstruction paths reproduce the exclusion without discovering a new witness. The same certificate supplies an explicit operational error lower bound and an open neighborhood of noise parameters with a positive obstruction; a concrete dephased strategy supplies a separate upper bound. The result narrows the question of which input promises permit simulations of indefinite causal order. Its scientific originality and external validation remain open.

## Data and code availability

The complete research archive is available in [quantum-causality-lab](https://github.com/PauloHSOliveira/quantum-causality-lab). The original evidence baseline is commit [d8ae8a0](https://github.com/PauloHSOliveira/quantum-causality-lab/tree/d8ae8a0869aa841c13480f67aa4199b2df53c64c); the revised evidence baseline is [1c6d81d](https://github.com/PauloHSOliveira/quantum-causality-lab/tree/1c6d81d248c8fa3af8759ecf5bda4baf01406cdc). See [reproducibility.md](reproducibility.md) for the archived artifact identifiers, verification commands and trust boundaries. The S8.6a–d evidence baseline is [b870f62](https://github.com/PauloHSOliveira/quantum-causality-lab/tree/b870f629668e735b94ff6abafd97b4e579fd0e7a). No new optimization is required to verify the reported certificate. The 33 additional targeted regression tests passed in separate runs and in the integrated S8.6e suite. The v0.3 suite collected 1,040 tests, with 1,037 passes, the same three historical optional-backend skips, and no failures or errors (170.65 s in the supplied console log). The archived XML contains exactly the union of all v0.2 and S8.6a–d test identities with matching outcomes. This is an internal regression run, not external replication.

## Declarations (to be confirmed before submission)

**AI assistance:** AI tools assisted mathematical exploration, code and test drafting, literature comparison, and manuscript preparation. The human researcher directed the project, ran and archived the computations, and must review and take responsibility for all scientific claims, code and citations before submission. No AI system is listed as an author.

**Author contributions, funding, competing interests and affiliation:** require explicit confirmation by the author; no funding or institutional affiliation is inferred.

## References

[1] J. Wechs, H. Dourdent, A. A. Abbott, and C. Branciard, “Quantum Circuits with Classical Versus Quantum Control of Causal Order,” PRX Quantum **2**, 030335 (2021). https://doi.org/10.1103/PRXQuantum.2.030335. In particular Proposition 5, Eqs. (30)–(31); corrected version https://arxiv.org/abs/2101.08796v3.

[2] J. Wechs, H. Dourdent, A. A. Abbott, and C. Branciard, “Erratum: Quantum Circuits with Classical Versus Quantum Control of Causal Order,” PRX Quantum **4**, 030901 (2023). https://doi.org/10.1103/PRXQuantum.4.030901.

[3] G. Chiribella, G. M. D'Ariano, P. Perinotti, and B. Valiron, “Quantum computations without definite causal structure,” Phys. Rev. A **88**, 022318 (2013). https://doi.org/10.1103/PhysRevA.88.022318.

[4] J. Bavaresco, H. Kristjánsson, M. Murao, T. Odake, M. T. Quintino, P. Taranto, and S. Yoshida, “Simulating the quantum switch with quantum circuits is computationally hard,” Nature Communications **16**, 10216 (2025). https://doi.org/10.1038/s41467-025-64996-6.

[5] Caisheng Cheng, “Simulating the quantum switch with quantum circuits is impossible,” preprint arXiv:2611.10615v1 (7 November 2026). https://arxiv.org/abs/2611.10615v1.

[6] Dantong Li, “Infinite or indefinite: the query cost of simulating the quantum switch,” preprint arXiv:2611.16229v1 (12 November 2026). https://arxiv.org/abs/2611.16229v1.

[7] Eli Goldin, “On Random Purifications of Isometries and Channels,” preprint arXiv:2611.04573v1 (3 November 2026). https://arxiv.org/abs/2611.04573v1.

[8] F. Johansson, “Arb: efficient arbitrary-precision midpoint-radius interval arithmetic,” IEEE Transactions on Computers **66**, 1281–1292 (2017). https://doi.org/10.1109/TC.2017.2690633. FLINT documentation: https://flintlib.org/.

[9] M. Fellous-Asiani, R. Mothe, L. Bresque, H. Dourdent, P. A. Camati, A. A. Abbott, A. Auffèves, and C. Branciard, “Comparing the quantum switch and its simulations with energetically constrained operations,” Phys. Rev. Research **5**, 023111 (2023). https://doi.org/10.1103/PhysRevResearch.5.023111.

## Appendix A. Exact rotation and basis specification

Use \(\varphi=(1+\sqrt5)/2\). Construct 120 quaternions from the eight signed coordinate axes, sixteen vectors \((\pm1,\pm1,\pm1,\pm1)/2\), and the 96 even permutations of \((0,\pm1/2,\pm\varphi/2,\pm\varphi^{-1}/2)\), with independent nonzero signs. Every quaternion has unit norm. For \(q=(w,x,y,z)\) take \(U(q)=wI-i(xX+yY+zZ)\), with \(X,Y,Z\) the Pauli matrices. Its induced SO(3) rotation is

\[
R(q)=\begin{pmatrix}
1-2(y^2+z^2)&2(xy-zw)&2(xz+yw)\\
2(xy+zw)&1-2(x^2+z^2)&2(yz-xw)\\
2(xz-yw)&2(yz+xw)&1-2(x^2+y^2)
\end{pmatrix}.
\]

Deduplicate by exact rotation matrices, identifying the two lifts q and −q of each rotation, then sort lexicographically by the row-major sequence of rational pairs \((a,b)\) for entries \(a+b\sqrt5\). Indices in \(Q\) are zero-based; either lift of a rotation gives the same channel. The source of this exact inventory is the archived exact.py, which is shared by the three reconstruction paths.

For the coupled basis use doubled spin \(p\) of a parent path and a normalized highest-weight column \(v\). The upward branch takes \(v\otimes|0\rangle\); the downward branch for \(p>0\) takes

\[
\sqrt{\frac p{p+1}}\left(\frac{J_-v}{p}\otimes|0\rangle-v\otimes|1\rangle\right).
\tag{A1}
\]

The latter is annihilated by \(J_+\), since \(J_+J_-v=pv\), and normalized because \(\|J_-v\|^2=p\). The sign in (A1) fixes the archived phase convention. For child doubled spin \(q\) and doubled magnetic weight \(m\), successive normalized lowerings divide by \(\sqrt{((q+m)/2)((q-m)/2+1)}\). The two branches are orthogonal irreps; induction on the number of spins gives a complete orthonormal basis. For the physical chronological representation, apply \(\epsilon^\dagger\) to each even zero-based target axis, i.e. \(|0\rangle\mapsto|1\rangle, |1\rangle\mapsto-|0\rangle\).

If \(v_{a,m}\) is a child column and \(v_{a',u}\) its parent, direct overlaps \(C_a(m,b)=\langle v_{a',u}\otimes b|v_{a,m}\rangle\) use \(u=m-(1-2b)\). The alternative trace transfer coefficient for two multiplicity paths with the same parent spin \(p\) is \(\sum_b C_a(p+1-2b,b)C_{a_2}(p+1-2b,b)\); the identity coefficient is \(\sum_b C_a(q,b)C_{a_2}(q,b)\). The highest-weight selection evaluates the scalar on an irrep, which is sufficient by covariance. Cross-parent terms vanish by orthogonality. The physical pseudoreality transformations cancel for retained overlaps and for partial traces. These constructions underlie the alternative interval reconstruction.

## Appendix B. Exact certificate specification

The dual witness is the NPZ file identified in the reproducibility supplement. Its exact arrays are the 19 history families of complex Hermitian reduced blocks, indexed by doubled spin, and eight 16-by-16 switch multipliers. The verifier interprets real and imaginary binary64 components as exact dyadics and replaces each matrix by its Hermitian part. The shift (18), pair inventory in Section 4.6, and dimensions in Section 4.4 completely fix the finite separation test. The root multiplier is the empty-history block z_empty. The exact root contribution to \(\beta\) is the trace of the reduced root block; the root is a single doubled-spin-one sector with one control and multiplicity one. The switch contribution uses the sum of eight unscaled real Frobenius pairings, not an average. The archived margin is \(64t-\beta\) rounded down with outward arithmetic. The code and binary witness, rather than decimal tables of eigenvalues, are the numerical data necessary for replay. Its SHA-256 is 058d654f89d17edd34024451ef1094ce8b919f505eab759204d0d0a3ead1026f. The integer coefficient and positivity algorithms in Section 6.2 use this same witness; the supplement specifies the exact artifact paths.
