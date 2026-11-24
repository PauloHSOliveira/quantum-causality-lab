# A finite-query obstruction to quantum switch simulation for depolarized qubit unitaries

**Manuscript v0.1 — 24 November 2026 — draft for expert review**

Author name, affiliation, correspondence address and ORCID to be confirmed by the human author before submission.

## Abstract

The quantum switch coherently controls the order in which two unknown quantum channels act on a target system. General-channel simulation obstructions do not, by restriction alone, exclude simulations on a smaller promised family of channels. We investigate deterministic quantum circuits with classical control of causal order (QC-CC) that are allowed at most two independent calls to each of two unknown qubit channels, promised to be unitary conjugations mixed with the completely depolarizing channel at fixed weight one half. The desired output is the full coherent control-target channel, with arbitrary control-target input. Using a chronological history quotient, elimination of intermediate positive operators, and simultaneous SU(2) twirling, we reduce universal feasibility to a necessary finite semidefinite system involving six terminal orders and eight pairs of exact rotations. An archived dual witness has a strictly positive certified separation margin greater than 0.000999. Two implementations reconstruct its coefficients and verify positivity in all 36 terminal blocks using ball arithmetic, with different constructions of the spin basis, causal adjoints, switch links and positivity tests. Conditional on the stated analytic reductions and interval-arithmetic trust assumptions, the witness excludes exact QC-CC simulation and gives a worst-case half-diamond-norm error lower bound of approximately 3.0142562 × 10⁻⁴. A continuity argument extends the obstruction to a nonzero neighborhood of the half-depolarizing point. The result concerns this restricted oracle model and query budget; it is not a general finite-query no-go theorem, experimental demonstration of indefinite causal order, or established priority claim.

**Keywords:** quantum switch; classically controlled causal order; noisy quantum channels; quantum combs; semidefinite programming; rigorous computation; diamond norm.

## 1. Introduction

A quantum circuit ordinarily connects operations through a specified sequence of uses. Classically controlled causal order enlarges this model by allowing the next operation to be selected on the basis of classical instrument outcomes, with quantum memory retained between calls [1,2]. The quantum switch instead uses a coherent quantum control of the two possible orders of a pair of channels [3].

For arbitrary unknown channels, finite-query obstructions are known, including computer-assisted results for two calls to each channel [4] and recent general finite-budget impossibility preprints [5,6]. The unitary promise changes the situation: when one of the channels is unitary, deterministic exact simulations with an extra call to that channel exist [4]. Hence an obstruction established over an unrestricted channel family need not survive a restriction of the inputs.

Here we study a continuous family strictly between the unitary and completely depolarizing cases. The noise model and noise strengths are known to the simulator, while the unitary components are unknown. The question is whether a single deterministic classically ordered adaptive circuit can reproduce the coherent switch for every pair in this family, using at most two queries per channel.

Our contributions within this model are:

1. A computer-assisted exclusion of universal exact QC-CC(2,2) simulation at depolarizing weights (1/2,1/2).
2. A reproduction of the same dual witness using two distinct implementations of its interval verification.
3. An explicit operational error lower bound and a local noise robustness corollary.

These contributions are stated relative to the positive-flow characterization of QC-CCs, the mathematical reductions proved below, and the correctness of the archived interval calculations. The computational results have been reproduced within the project but have not yet undergone independent external review.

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

The slot Choi matrices have dimension four and trace two; external channel Choi matrices have dimension 16 and trace four. All coordinate adjoints below are taken with the real, unweighted Hilbert–Schmidt pairing \(\langle M,N\rangle=\operatorname{Re}\operatorname{Tr}(M^\dagger N)\).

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

**Theorem 1 (computer-assisted exact exclusion).** Under the oracle assumptions in Section 2, no deterministic QC-CC strategy with at most two queries to each channel exactly realizes \(\mathcal S(A_{1/2,U},B_{1/2,V})\) for all \(U,V\in SU(2)\), subject to the positive-flow characterization and verified coefficient reconstruction described in Sections 4–6.

**Theorem 2 (quantitative error).** Under the same assumptions, every admissible strategy satisfies

\[
e_{1/2,1/2}(\mathcal C)\ge B,
\quad
B=\frac{412646679761716699228119109375}
{1368983420083973489278845917855744}
\approx 0.00030142562262471006.
\tag{5}
\]

The rational expression, not its decimal display, is the certified lower bound.

**Corollary 3 (local noise robustness).** For \(r=\max\{|\eta-1/2|,|\lambda-1/2|\}\), every deterministic QC-CC(2,2) strategy satisfies

\[
e_{\eta,\lambda}(\mathcal C)\ge B-6r.
\tag{6}
\]

In particular, for \(r\le1/25000\) the right-hand side is strictly greater than \(0.0000614\). Exact simulation is excluded throughout the closed square \([0.49996,0.50004]^2\). This larger square follows algebraically from the archived sharp bound and the hybrid inequality; it is not a new numerical feasibility calculation at the surrounding points.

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

In particular, terminal branches need not be separately normalized combs. Their weights can depend on the external input and on channel outcomes. Replacing this model with a convex mixture of independently normalized fixed orders would be a restriction and would not establish Theorem 1.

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

There are 18 nonempty histories and 19 residual families including the root.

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

The full terminal dimension is 4096. The six orders give 36 PSD blocks and 1,612,416 real Hermitian coordinates before affine constraints. The largest PSD block has dimension 360. Prefix operators at depth \(k\) contain \(2k\) target spins and one control; \(S_h\) has \(2k+1\) target spins and one control.

### 4.5 Reduced causal coefficients

A spin path records the successive doubled spins \(p_1=1,p_{k+1}=p_k\pm1\ge0\). Appending a spin defines the standard coupled basis. For a child doubled spin \(q\) and parent doubled spin \(p\), tracing the last spin maps a pair of multiplicity paths to their parent paths with coefficient \((q+1)/(p+1)\) when the parent spins agree. Appending identity has coefficient 1 in those entries. Other parent-spin cross terms vanish by equivariance and irreducible orthogonality.

To see the trace factor, expand the child spin vectors into a parent magnetic basis times the final qubit. By covariance the traced invariant matrix is scalar on the parent irrep. For a diagonal multiplicity matrix unit, trace preservation fixes the scalar to the child irrep dimension divided by the parent irrep dimension. For an off-diagonal multiplicity matrix unit with the same parent spin, the tensor-product coupling coefficients are independent of the earlier path, so the scalar is identical to the diagonal case. Inserting identity restricts to the corresponding child subspaces with coefficient 1 by orthonormality. These statements assume a common phase convention for the coupled bases, as explicitly specified and audited in Appendix A. Tracing the final control as well adds the usual diagonal control-index sum.

### 4.6 Finite necessary constraints

Let \(Q\) be the following ordered set of eight pairs of indices into the exact 60-element rotation inventory (Appendix A):

\[
Q=((0,0),(0,34),(3,3),(3,21),(11,5),(11,24),(19,14),(59,59)).
\]

For each pair \(i\) let \(L_i\) be the sum of the chronological link maps across all six terminal orders and let \(S_i\) be the Choi matrix of the switch. If a universal exact simulator exists, the twirled blocks necessarily satisfy

\[
X\succeq0,\quad E(X)=b_E,\quad
L_i(X)=S_i\ (i=1,\ldots,8),\quad
\sum_{h,j}(2j+1)\operatorname{Tr}X_{h,j}=64.
\tag{15}
\]

Here \(b_E\) is the root identity and zero at all other histories. No converse from the eight pairs to universal equality is needed. The pair selection can be data-dependent: every pair is a member of the promised family, and a rigorous infeasibility witness suffices for the necessary system.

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

Candidate discovery is logically separate from certificate verification. The verifier does not need to reproduce the optimization trajectory. Negative or inconclusive numerical runs are not evidence for feasibility.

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

The terminal causal contribution is \(T_F^*(z_h+\tfrac12 T_9^*D_4)\), obtained by substituting (19) recursively. The two implementations use these two assemblies and different coefficient constructions.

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

This indexing corresponds to the external order \(C_{\rm in},T_{\rm in},C_{\rm out},T_{\rm out}\). The sum over magnetic weights is essential: a reduced block represents repeated copies on an irrep, not a normalized magnetic average.

## 6. Rigorous computational verification

All exact rotation coefficients lie in \(\mathbb Q(\sqrt5)\); normalized spin and Kraus coefficients are evaluated by ball arithmetic. Every stored floating-point multiplier and every numerical congruence proposal is interpreted as an exact dyadic number. Operations on these inputs yield outward enclosures of the intended exact matrices. The proof relies on the mathematical reductions, correct software implementation and the enclosure guarantees of FLINT/Arb [8].

The original implementation reconstructs coupled columns by Clebsch–Gordan recursion, causal traces by irrep ratios, target Choi matrices by bilinear contraction, and link adjoints by blockwise contraction. It proposes congruence matrices from numerical eigensystems. Strict diagonal dominance of the interval-enclosed Hermitian congruence certifies positive definiteness, hence invertibility of the square congruence and positivity of the shifted matrix itself.

The alternative implementation constructs coupled columns by highest-weight vectors and total lowering, evaluates trace and identity coefficients by tensor-product overlaps, evaluates each leaf adjoint using (20), builds the switch using Kraus products, and contracts the external link weights using flattened multiplicity pairs. Its independent positivity criterion starts with a numerical midpoint Cholesky proposal \(U=(L^\dagger)^{-1}\). For each shifted matrix \(A=H_{h,j}-t(2j+1)I\), it encloses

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

The Pauli twirl realizes complete depolarization, so these Kraus matrices give (1) at half noise. All 25 coherent products in (2) are retained. This independently reconstructs the target rather than replacing it by a dephased switch.

### 6.1 Archived results

| Implementation | Precision (bits) | Positive blocks | Certified margin (approx.) | Wall time (s) | Peak sampled RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| Original | 96 | 36/36 | 0.001 | 149.78 | 963.48 |
| Original | 160 | 36/36 | 0.001 | 218.15 | 1045.47 |
| Alternative | 96 | 36/36 | 0.001 | 152.11 | 445.05 |

The timings are archived operator measurements, not a controlled performance benchmark. Both implementations use the same witness and shift. The two precision levels of the original verifier are consistency checks, not independent mathematical proofs. The alternative verifier does not execute the production numerical replay.

The smaller of the two archived 96-bit lower margin endpoints is

\[
\Delta_{\min}=\frac{79228162514249606251798869}{2^{96}}
> \frac{999}{10^6}.
\tag{25}
\]

All 36 shifted matrices were verified strictly positive in each complete run. Both the original and alternative 96-bit certificates are pinned by the error-bound audit. Their exact endpoint arithmetic is checked separately. The archived alternative run used python-flint 0.9.0.

Component-level comparison audits cover:

| Component | Archived coverage |
|---|---:|
| Leaf-path causal adjoint | 36 blocks, 1,612,416 entries |
| Standard/physical coupled columns | 2,796,200 coordinates including implicit common zeros |
| Column norms | 2,046 |
| Partial-trace transfer coefficients | 13,608 |
| Identity-insertion transfer coefficients | 13,608 |
| Sampled incompatible-parent overlaps | 6,830 |
| Causal fixture matrices | 324,068 complex entries |
| Channel Choi entries | 160 |
| Switch target entries | 2,048 |
| Actual-witness link adjoints | 12,899,328 complex entries across 288 pair-sector combinations |

The component audits require intersecting enclosures (a difference enclosure containing zero) with a small prescribed width bound. This is a consistency check, not an assertion that equality follows merely from intersecting intervals. The complete alternative certification instead verifies (17) using its own reconstructed enclosures.

The archived Phase 7 consolidated test suite passed 45 tests, and the operational-bound suite passed 15. Earlier full-suite evidence contains 863 passing and three skipped tests. The failed initial phase-convention regression and its successful retry are both retained; the correction aligned the alternative basis to the original phase convention without changing the original witness or certifier. Full Gram orthogonality at ten spins was not independently enumerated; the mathematical coupling construction supplies orthogonality, with small dense checks.

The two implementations share FLINT, the exact quaternion inventory, the mathematical model, and the witness. They are alternative implementations within the same research project, not an independent external replication.

**Proof of Theorem 1.** Sections 4.1–4.6 map any universal simulator to a solution of (15). The archived calculations in this section verify (17) with (18) and the positive margin (25). The dual separation argument in Section 5 therefore excludes (15), and hence excludes the hypothesized universal simulator, within the stated proof and software assumptions.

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

Substitution of the rational upper sum and (25) into (28) gives exactly \(B\) in (5). This proves Theorem 2. This quantity is a guaranteed lower bound on worst-case half-diamond distance, not the optimal attainable error, a failure probability measured on hardware, or the normalized dual objective. We do not claim that the eight pairs alone are a hard set for arbitrary noncovariant simulators.

## 8. Robustness under changes in noise strength

For \(r=\max(|\eta-1/2|,|\lambda-1/2|)\), affine dependence on the noise parameters gives

\[
\tfrac12\|A_{\eta,U}-A_{1/2,U}\|_\diamond\le r,\qquad
\tfrac12\|B_{\lambda,V}-B_{1/2,V}\|_\diamond\le r.
\tag{29}
\]

Any two channels are at half-diamond distance at most one. Hold a padded strategy's internal operations fixed. At each chronological call, represent the classically chosen oracle by a block-diagonal channel that applies the selected box conditional on a classical label, dephasing that label if necessary. The half-diamond distance between the perturbed and central versions of this controlled oracle is at most \(r\): after classical dephasing the input is a direct sum and the trace-norm bound holds on each block with its corresponding weight. Replacing the four oracle uses one at a time, with all other deterministic operations fixed, bounds the difference in the simulator outputs by \(4r\). This also covers strategies that choose the order from prior measurement outcomes.

The switch difference is at most \(2r\), since fixing one of its input channels gives a deterministic one-slot superchannel, which is contractive in diamond norm on channel differences. Apply the triangle inequality to the two simulator outputs and the two targets at a fixed pair \(U,V\), then take the supremum:

\[
e_{1/2,1/2}(\mathcal C)\le e_{\eta,\lambda}(\mathcal C)+6r.
\tag{30}
\]

A strategy designed for the perturbed promise is an admissible fixed strategy when evaluated at the center, with its internal operations unchanged. Therefore Theorem 2 applies to the left side of (30) and proves Corollary 3. In particular, \(B-6/25000\approx0.00006142562262471006>0.0000614\). No monotonicity in either noise parameter is inferred.

## 9. Relation to prior work

The arbitrary-channel obstruction with the same finite query budget [4] does not alone imply Theorem 1, since a simulator valid on our promise is not required to simulate arbitrary channels. The recent general-channel finite-budget no-go preprints [5,6] use, in their general-channel reductions, mixtures involving the identity channel. A promised half-depolarized unitary has Bloch matrix \(T=R/2\) with \(R\in SO(3)\), and consequently \(T^{\mathsf T}T=I_3/4\). Such identity mixtures need not preserve that promise. The polynomial

\[
\|T\|_F^2-3/4
\tag{31}
\]

vanishes on the promise but not, for example, at the completely depolarizing channel. The latter is a convex combination of four promised channels with Pauli unitary components. Because the two repeated uses give a polynomial of degree at most two in each channel separately, a linear span or convex hull argument by itself cannot extend equality to all such mixtures.

This observation identifies a specific obstacle to directly reusing general-channel arguments; it does not prove that no indirect reduction of this problem to prior results exists. Recent asymptotic approximate-simulation lower bounds [6,7] concern different families or scaling regimes and do not by their stated scope directly provide the explicit qubit bound (5). Work on energetically constrained switch implementations [9] concerns distinct implementation assumptions. The fixed noise promise has full-rank Choi spectrum \((5/4,1/4,1/4,1/4)\), but full rank alone does not imply non-simulability: if both channels are completely depolarizing, they are known and their switch can be implemented directly.

The literature comparison is targeted through 24 November 2026, not exhaustive. No prior result with the complete combination of the specified promise, coherent interface, QC-CC budget and quantitative bound has been identified in the reviewed sources. An indirect derivation or unreviewed prior work remains possible. The November preprints are identified as preprints, not peer-reviewed results.

## 10. Limitations and future directions

The result is confined to deterministic, memoryless black-box qubit channels, the full coherent control-target interface, and the budget (2,2). It does not address arbitrary query counts for this promise, heralded simulation, a simulator with access to the channels' environments, correlated repeated uses, or a fixed-control/measurement-only target. It establishes no optimal diamond error or global noise phase boundary. The certified local square is small; extending it requires a stronger witness, a sharper continuity bound, or new analysis.

The proof is computer-assisted and depends on the QC-CC characterization, the chronological quotient, covariance, correct Schur and link coefficients and interval arithmetic. The code comparisons and regression tests support, but do not substitute for, the analytic justification. A proof in a separate verified arithmetic framework, independently generated rotation and coefficient implementations, or a simpler analytic obstruction would strengthen confidence. External specialists should review the model, reductions, dual inequality, operational corollary and possible prior-art implications. No physical quantum device was used; the calculation was performed on a conventional computer. The result concerns the mathematical capabilities of oracle circuits, not the ability of classical computers to numerically simulate known small quantum systems.

## 11. Conclusion

Under the specified oracle model and mathematical reductions, the archived dual witness excludes exact deterministic classically controlled simulation of the coherent quantum switch using two calls per half-depolarized unknown qubit channel. A second coefficient reconstruction and a different interval positivity test reproduce the exclusion without discovering a new witness. The same certificate supplies an explicit operational error lower bound and an open neighborhood of noise parameters with a positive obstruction. The result narrows the question of which input promises permit simulations of indefinite causal order. Its scientific originality and external validation remain open.

## Data and code availability

The complete research archive is available in [quantum-causality-lab](https://github.com/PauloHSOliveira/quantum-causality-lab). The evidence baseline is commit [d8ae8a0869aa841c13480f67aa4199b2df53c64c](https://github.com/PauloHSOliveira/quantum-causality-lab/tree/d8ae8a0869aa841c13480f67aa4199b2df53c64c). See [reproducibility.md](reproducibility.md) for the archived artifact identifiers, verification commands and trust boundaries. No new optimization is required to verify the reported certificate.

## Declarations (to be confirmed before submission)

**AI assistance:** AI tools assisted mathematical exploration, code and test drafting, literature comparison, and manuscript preparation. The human researcher directed the project, ran and archived the computations, and must review and take responsibility for all scientific claims, code and citations before submission. No AI system is listed as an author.

**Author contributions, funding, competing interests and affiliation:** require explicit confirmation by the author; no funding or institutional affiliation is inferred.

## References

[1] J. Wechs, H. Dourdent, A. A. Abbott, and C. Branciard, “Quantum Circuits with Classical Versus Quantum Control of Causal Order,” PRX Quantum **2**, 030335 (2021). https://doi.org/10.1103/PRXQuantum.2.030335. In particular Proposition 5, Eqs. (30)–(31); corrected version https://arxiv.org/abs/2101.08796v3.

[2] J. Wechs, H. Dourdent, A. A. Abbott, and C. Branciard, “Erratum: Quantum Circuits with Classical Versus Quantum Control of Causal Order,” PRX Quantum **4**, 030901 (2023). https://doi.org/10.1103/PRXQuantum.4.030901.

[3] G. Chiribella, G. M. D'Ariano, P. Perinotti, and B. Valiron, “Quantum computations without definite causal structure,” Phys. Rev. A **88**, 022318 (2013). https://doi.org/10.1103/PhysRevA.88.022318.

[4] J. Bavaresco, H. Kristjánsson, M. Murao, T. Odake, M. T. Quintino, P. Taranto, and S. Yoshida, “Simulating the quantum switch with quantum circuits is computationally hard,” Nature Communications **16**, 10216 (2025). https://doi.org/10.1038/s41467-025-64996-6.

[5] C. Cheng, “Simulating the quantum switch with quantum circuits is impossible,” preprint arXiv:2611.10615 (2026). https://arxiv.org/abs/2611.10615.

[6] D. Li, “Infinite or indefinite: the query cost of simulating the quantum switch,” preprint arXiv:2611.16229 (2026). https://arxiv.org/abs/2611.16229.

[7] E. Goldin, “On Random Purifications of Isometries and Channels,” preprint arXiv:2611.04573 (2026). https://arxiv.org/abs/2611.04573.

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

Deduplicate to 60 rotations, then sort lexicographically by the row-major sequence of rational pairs \((a,b)\) for entries \(a+b\sqrt5\). Indices in \(Q\) are zero-based; either lift of a rotation gives the same channel. The source of this exact inventory is the archived exact.py, which is shared by the two verifiers.

For the coupled basis use doubled spin \(p\) of a parent path and a normalized highest-weight column \(v\). The upward branch takes \(v\otimes|0\rangle\); the downward branch for \(p>0\) takes

\[
\sqrt{\frac p{p+1}}\left(\frac{J_-v}{p}\otimes|0\rangle-v\otimes|1\rangle\right).
\tag{A1}
\]

The latter is annihilated by \(J_+\), since \(J_+J_-v=pv\), and normalized because \(\|J_-v\|^2=p\). The sign in (A1) fixes the archived phase convention. For child doubled spin \(q\) and doubled magnetic weight \(m\), successive normalized lowerings divide by \(\sqrt{((q+m)/2)((q-m)/2+1)}\). The two branches are orthogonal irreps; induction on the number of spins gives a complete orthonormal basis. For the physical chronological representation, apply \(\epsilon^\dagger\) to each even zero-based target axis, i.e. \(|0\rangle\mapsto|1\rangle, |1\rangle\mapsto-|0\rangle\).

If \(v_{a,m}\) is a child column and \(v_{a',u}\) its parent, direct overlaps \(C_a(m,b)=\langle v_{a',u}\otimes b|v_{a,m}\rangle\) use \(u=m-(1-2b)\). The alternative trace transfer coefficient for two multiplicity paths with the same parent spin \(p\) is \(\sum_b C_a(p+1-2b,b)C_{a_2}(p+1-2b,b)\); the identity coefficient is \(\sum_b C_a(q,b)C_{a_2}(q,b)\). The highest-weight selection evaluates the scalar on an irrep, which is sufficient by covariance. Cross-parent terms vanish by orthogonality. The physical pseudoreality transformations cancel for retained overlaps and for partial traces. These constructions underlie the alternative interval reconstruction.

## Appendix B. Exact certificate specification

The dual witness is the NPZ file identified in the reproducibility supplement. Its exact arrays are the 19 history families of complex Hermitian reduced blocks, indexed by doubled spin, and eight 16-by-16 switch multipliers. The verifier interprets real and imaginary binary64 components as exact dyadics and replaces each matrix by its Hermitian part. The shift (18), pair inventory in Section 4.6, and dimensions in Section 4.4 completely fix the finite separation test. The exact root contribution to \(\beta\) is the trace of the reduced root block; the root is a single doubled-spin-one sector with one control and multiplicity one. The switch contribution uses the sum of eight unscaled real Frobenius pairings, not an average. The archived margin is \(64t-\beta\) rounded down with outward arithmetic. The code and binary witness, rather than decimal tables of eigenvalues, are the numerical data necessary for replay.
