# S8.2 — Mathematical strengthening and response to review

Status: analytic supplement for review; new rational audit and regression
tests pending operator execution. Baseline ecdd0b7edd37f098f4b661a09975b25881f0e707.
Historical witness, certificates and manuscript v0.1 are unchanged.
All statements below use the oracle model and error convention in that
manuscript. The lower bounds remain conditional on the archived certified
separation and analytic reductions. No new optimization is needed.

## 1. Notation and main results

Write \(d(\Phi,\Psi)=\|\Phi-\Psi\|_\diamond/2\). Let
\(e_*(\eta,\lambda)=\inf_{\mathcal C} e_{\eta,\lambda}(\mathcal C)\)
over deterministic QC-CC(2,2) strategies. Define the existing exact
rational certificate lower bound

\[
B=\frac{412646679761716699228119109375}
{1368983420083973489278845917855744}.
\]

Put \(a=|\eta-1/2|\), \(b=|\lambda-1/2|\), \(r=\max(a,b)\).
We prove the following strengthened inequalities:

\[
\boxed{
\max(0,B-\tfrac94(a+b))
\le e_*(\eta,\lambda)
\le \tfrac12(1-\tfrac34\eta\lambda).
}
\tag{S1}
\]

The upper bound is the exact worst-case error of a particular
dephased-switch strategy, not the exact optimum. At the center,

\[
B\le e_*(1/2,1/2)\le13/32.
\tag{S2}
\]

The lower bound implies \(e_*\ge B-\tfrac92r\), and strict exclusion
whenever \(a+b<4B/9\), or in particular \(r<2B/9\).
These are sufficient regions, not phase boundaries. At equality in
the displayed radii the argument alone does not certify positivity.

## 2. Exact noise distance

For a qubit let \(\mathcal P_\mu=\operatorname{Ad}_{\sigma_\mu}\),
where \(\sigma_0=I\), and the other three are the Pauli matrices.
Complete depolarization is \(\mathcal D=\tfrac14\sum_{\mu=0}^3\mathcal P_\mu\).
Thus

\[
\operatorname{Id}-\mathcal D=
\tfrac34\operatorname{Id}-\tfrac14\sum_{\mu=1}^3\mathcal P_\mu.
\]

Every CPTP map has diamond norm one, giving an upper bound \(3/2\)
on this difference by the triangle inequality. On a normalized
maximally entangled two-qubit state, the four Pauli channels
produce four orthogonal Bell states. The difference has eigenvalues
\(3/4,-1/4,-1/4,-1/4\), so its trace norm is \(3/2\), attaining
the upper bound. Unitary composition preserves diamond norm and
\(\operatorname{Ad}_{U^\dagger}\circ\mathcal D=\mathcal D\).
Consequently

\[
d(\operatorname{Ad}_U,\mathcal D)=3/4,\qquad
d(A_{\eta,U},A_{\eta',U})=\tfrac34|\eta-\eta'|.
\tag{S3}
\]

The analogous formula holds for B.

## 3. Adaptive hybrid lemma

**Lemma.** For a fixed deterministic classically controlled strategy
with at most \(n_A,n_B\) independent memoryless calls, replacing
\(A,B\) by \(A',B'\) changes its external channel by at most

\[
n_A d(A,A')+n_B d(B,B').
\tag{S4}
\]

**Proof.** Pad unused calls after termination as in manuscript Section
4.1. To replace A while holding B fixed, group the strategy by
successive occurrences of A, rather than chronological positions of
all oracle calls. Before the first A call, between successive A
calls, and after the final A call, sum over all possible classical
histories up to the next A occurrence (or final output). These maps
include the fixed B channel, known gates, measurement instruments,
recorded classical histories, storage of the external output when
needed, and dummy operations. Each map is CPTP: for every incoming
history, completeness of the instruments and trace preservation of
B imply that the sum over all resulting histories preserves trace;
padding ensures the next A occurrence exists when required.
Classical history and the conditional quantum memory are represented
in a common direct-sum memory space; known routing maps deliver the
next A input to a designated qubit wire. Thus with B fixed the
external channel admits a sequence of \(n_A\) unconditional
occurrences of A separated by fixed CPTP maps on memory and oracle
wires. This is an analysis of the strategy with B held fixed,
not an assumption that the simulator knows B.

Replace A by A' one occurrence at a time. Each hybrid differs
at exactly one call; preceding and following maps are CPTP,
and the identity on memory is allowed in the diamond norm.
Submultiplicativity and the triangle inequality bound the sum by
\(n_A d(A,A')\). Apply the same argument replacing B with B'
while holding A' fixed. This proves (S4). It does not require
coupling measurement outcomes or bounding the probability of
classical branch disagreement. The entire output channel, including
all adaptive routing, is controlled by the norm inequality.

For comparison, the simpler four-chronological-slot construction
gives \(4\max(d(A,A'),d(B,B'))\), by treating the selected oracle as
a classical block-diagonal channel. Equation (S4) is stronger for
unequal changes and agrees when the two distances are equal.

## 4. One-slot switch contractivity

With B fixed, choose a unitary dilation \(V_B\) on the target and
an initialized environment E such that tracing E realizes B.
Controlled on C=1, apply \(V_B\) before the single unknown A call;
controlled on C=0, apply \(V_B\) afterwards. Use the same environment
throughout and trace it at the end. The dilation is used exactly once
in each coherent branch. If \(a_i\) are Kraus operators of A and
\(b_k=\langle k|V_B|0\rangle\) those of B, the resulting Kraus operators
are precisely the switch Kraus operators (2) of the manuscript.

This exhibits the map from A to the full switch as
\(\mathcal F_B\circ(A\otimes\operatorname{Id}_M)\circ\mathcal E_B\),
for fixed CPTP preprocessing and postprocessing. Their diamond norms
are one. Hence replacing A by A' changes the output by at most
\(d(A,A')\). The same construction with roles reversed works for B.
The dilation is an analytical representation of the target
superchannel with the other channel fixed, not an allowed
implementation of the original two-unknown-oracle task.

Therefore

\[
d(\mathcal S(A,B),\mathcal S(A',B'))
\le d(A,A')+d(B,B').
\tag{S5}
\]

## 5. Refined stability region

Hold all internal operations of a strategy designed for the
perturbed promise fixed, including any constants depending on
\(\eta,\lambda\). It is then also an admissible strategy at the
center: only the oracle channels change. Equations (S3)–(S5)
with \(n_A=n_B=2\) give a simulator change bounded by
\(3(a+b)/2\) and a target change bounded by \(3(a+b)/4\).
The triangle inequality at each U,V followed by the supremum yields

\[
e_{1/2,1/2}(\mathcal C)
\le e_{\eta,\lambda}(\mathcal C)+\tfrac94(a+b).
\]

Use the archived center bound and take the infimum over all
perturbed-promise strategies. This establishes the lower bound
in (S1), with nonnegativity added trivially.

The square \(r\le1/20000=0.00005\) gives

\[
B-\tfrac92r\ge B-9/40000
= \frac{65390881401764165087736736160911}
{855614637552483430799278698659840000}
> 0.0000764 .
\tag{S6}
\]

The full strict-positive region derived from this particular lower
bound is the open diamond \(a+b<4B/9\) (intersected with the physical
parameter domain). Its largest centered open square has radius
\(2B/9\approx0.00006698347\). The chosen closed square avoids the
zero-guarantee boundary and retains an explicit positive lower
bound. The earlier radius 1/25000 and constant 6 are valid but
weaker. The region is small; it establishes local stability of the
obstruction, not practical noise tolerance or a global phase diagram.

## 6. Explicit attainable upper bound

Define \(\mathcal C_{\rm deph}\) by measuring C in its computational
basis, routing the target through A then B on outcome 0 and B then A
on outcome 1, and preparing the corresponding output control state.
This deterministic QC-CC strategy uses one call per channel and
is therefore allowed under the (2,2) budget. It implements the
switch followed by complete dephasing of its output control:

\[
\mathcal C_{\rm deph}(A,B)=
(\mathcal Z_{\rm deph}\otimes\operatorname{Id})\circ\mathcal S(A,B).
\]

A bound of 1/2 follows immediately because
\(\mathcal Z_{\rm deph}=(\operatorname{Id}+\operatorname{Ad}_Z)/2\).
For the promised channels we can sharpen this and compute the exact
worst-case error of this particular strategy.

For the (0,1) control block define the linear interference map

\[
M_{A,B}(X)=\sum_{i,k}b_k a_i X b_k^\dagger a_i^\dagger .
\tag{S7}
\]

The switch-minus-dephased difference has only off-diagonal control
blocks: on a Hermitian input with block X in position (0,1), its
output is \(\begin{pmatrix}0&M(X)\\M(X)^\dagger&0\end{pmatrix}\),
with the identity on any reference implicit. Its trace norm equals
\(2\|M(X)\|_1\). On any positive trace-one input including a reference,
\(\|X\|_1\le\sqrt{\operatorname{Tr}\rho_{00}\operatorname{Tr}\rho_{11}}
\le1/2\). This follows by writing a positive matrix as a Gram
factorization and using the Schatten Cauchy–Schwarz inequality.
The difference of two channels is Hermiticity preserving and its
diamond norm is the maximum output trace norm on density operators
with a reference (standard channel discrimination characterization).
Thus the half-diamond error is at most \(\|M\|_\diamond/2\).

The map M is separately linear in the channels (each term contracts
one Kraus operator and its conjugate from each channel). It therefore
decomposes into four terms with weights
\((1-\eta)(1-\lambda),(1-\eta)\lambda,\eta(1-\lambda),\eta\lambda\).
For the respective unitary and depolarizing components:

\[
\begin{aligned}
M_{\operatorname{Ad}_U,\operatorname{Ad}_V}(X)
 &= VU X (UV)^\dagger,\\
M_{\operatorname{Ad}_U,\mathcal D}(X)
 &= \operatorname{Tr}(UX) U^\dagger/2,\\
M_{\mathcal D,\operatorname{Ad}_V}(X)
 &= V\operatorname{Tr}(XV^\dagger)/2,\\
M_{\mathcal D,\mathcal D}(X)&=X/4.
\end{aligned}
\tag{S8}
\]

The middle two expressions use the depolarizing map directly; their
completely bounded trace norms are at most one. For example,
\((\operatorname{Tr}_T[(U\otimes I_R)X])\) has trace norm at most
\(\|X\|_1\), by trace-norm duality and unitary invariance, and
tensoring with \(U^\dagger/2\) leaves trace norm unchanged.
For the last expression use Kraus matrices
\(e_{ij}=|i\rangle\langle j|/\sqrt2\) for both channels. The two
products enforce the Kronecker constraints \(l=i,k=j\) in
\(e_{kl}e_{ij}X(e_{ij}e_{kl})^\dagger\); the surviving sum is
\(\frac14\sum_{i,j}X_{ji}|j\rangle\langle i|=X/4\).
The first term has completely bounded trace norm one by unitary
left/right multiplication. The last has norm 1/4. Hence

\[
\|M\|_\diamond\le1-\tfrac34\eta\lambda.
\tag{S9}
\]

Equality of the resulting worst-case error bound is attained at
U=V=I. Take a control \(|+\rangle\) and any target density operator
\(\tau\). For that pair the interference map is a positive linear
combination of Id and D with coefficients
\((1-\eta)(1-\lambda)+\eta\lambda/4\) and
\((1-\eta)\lambda+\eta(1-\lambda)\). The output interference on
\(\tau\) is positive and has trace \(1-3\eta\lambda/4\). Since the
input off-diagonal block is \(\tau/2\), its difference trace norm
is \(1-3\eta\lambda/4\). Therefore

\[
e_{\eta,\lambda}(\mathcal C_{\rm deph})
=\tfrac12(1-\tfrac34\eta\lambda).
\tag{S10}
\]

This establishes the upper bound in (S1) and the center value
13/32. It does not imply a lower bound on all strategies of 13/32.
In particular at complete depolarization a different strategy can
implement the known switch exactly. The gap between the certified
lower bound and this constructive upper bound is large. Neither
tightness nor present experimental distinguishability is established.

## 7. Answers to the seven technical questions

**Q1 — Trace 64.** Root flow gives sum Tr R = dim P = 4.
Tracing each internal equation doubles this sum at each next
depth because dim O_k = 2; terminal normalization doubles it
once more. Thus the terminal trace is \(4\cdot 2^4=64\).
In Schur coordinates each irrep contributes its dimension
\(2j+1\) times the block trace. It is not the number of pairs
times the trace of a switch Choi matrix.

**Q2 — Negative shift.** The condition is \(H\succeq tD\) with
\(D_{h,j}=(2j+1)I\). A negative \(t\) is allowed because the
separation is \(64t-\beta>0\), not \(t>0\). The numerical
proposal places t between beta/64 and the smallest weighted
spectral floor; only interval checks certify the inequality.
It is a dual bookkeeping scalar without direct physical meaning.

**Q3 — Magnetic sum.** All \(m=-j,-j+1,\ldots,j\) for a fixed
physical spin j occur in the compression of the physical link
adjoint; there is no averaging or omission of weights. In
doubled-spin notation the index steps by two from -2j to 2j.

**Q4 — Choi indexing.** For binary digits \(c=(c_{\rm in},c_{\rm out})\),
\(p=(t_{\rm in},t_{\rm out})\) encoded as integers 0..3, row-major
external indexing is \(8c_{\rm in}+4t_{\rm in}+2c_{\rm out}+t_{\rm out}\).
For example c=2=(1,0), p=1=(0,1) gives index 9, the bit string
1001. This is input control/target then output control/target.

**Q5 — Homogeneity.** Scale *all* z,Y,t by alpha>0. Then H,beta,
the exact margin and the sum of multiplier norms scale by alpha,
so the exact dual-ratio bound is invariant. Finite rational
rounding of endpoints may alter a computed conservative bound
slightly; the unrounded ratio is invariant. The raw dual margin
is not an intrinsic distance and its absolute size alone is
not a scientific objection.

**Q6 — Radius.** The previous radius was a rational conservative
choice. The refined strict region and chosen closed square are
specified in Section 5. No numerical feasibility tests at the
boundary or outside are implied.

**Q7 — Theorem terminology.** Retain Theorem for a scoped
computer-assisted mathematical result, state its dependencies
explicitly and distinguish it from a general no-go claim.
The terminology is not a substitute for external review.

## 8. Additional manuscript clarifications

- Partial trace coefficient: for a child irrep of dimension q+1
  with parent spin dimension p+1, the partial trace of the child
  irrep identity is invariant on the parent irrep and hence
  equals c I by Schur's lemma; trace equality gives
  c(p+1)=q+1. For off-diagonal multiplicity paths with the same
  parent spin, identical coupling coefficients yield the same
  factor. Different parent-spin cross terms vanish by equivariance.
  This derives the ratio in the unweighted reduced coordinate map.
- Leaf-path causal adjoint: substitute
  \(G_{h[:k-1]}=z_{h[:k-1]}+T_{2k-1}^*D_{k-1}/2\)
  into the shared-prefix formula for \(P_{h[:k]}\).
  The root initializes \(D_1\); induction gives the recurrence
  (20) of the manuscript and the final \(T_F^*\) term. Both
  expressions therefore assemble the same adjoint, not two proofs
  of different models.
- The Choi dimension is 4 by 4 for each qubit slot and 16 by 16
  for the full external channel. The terminal physical matrix
  dimension is \(4\cdot 2^{10}=4096\). The diamond factor eight is
  the input dimension four times the half-diamond convention's
  factor two.
- Positive congruence proves positive definiteness of the
  shifted matrix, but a lower bound on the congruence's eigenvalue
  is not directly a lower bound on the original matrix eigenvalue
  without accounting for the congruence norm. Do not relabel
  archived row margins as original spectral margins.
- The two verifiers are distinct reconstruction code paths
  within shared mathematical, witness, rotation and FLINT
  infrastructure. A basis phase alignment is necessary for
  interpreting the same archived coordinates. No independent
  external replication or formal proof assistant is claimed.

## 9. Gates and next work

The exact arithmetic audit computes (S6), both open-region radii,
and the constructive center upper bound from the pinned archived
and reproduced center result. Regression fixtures check (S3)
and (S8)–(S10) on matrix units and representative unitary inputs.
Finite fixtures do not prove universal identities; the analytical
arguments above are the justification.

The deterministic eight-pair selection and sensitivity analysis
are S8.3. Alternate arithmetic infrastructure is S8.4. The
bibliography and manuscript revisions, formal response to the
review and external validation remain separate gates. No claim of
novelty or external acceptance is made.


## 10. Operator commands and acceptance

From a clean checkout with the existing Python environment:

    git fetch origin
    git switch research/s8.2-mathematical-strengthening
    source .venv312/bin/activate

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_audit_s802_strengthened_bounds.py -o addopts='' -v --junitxml=evidence/s802-strengthened-bounds-tests.xml

    python scripts/audit_s802_strengthened_bounds.py --output evidence/s802-strengthened-bounds.json

Expected 14 passing tests, status S802_STRENGTHENED_BOUND_AUDIT_PASS,
closed square lower greater than 764/10^7, open square radius 2B/9,
center upper 13/32 and zero optimizer calls. The script reruns the
archived S7.4 rational audit and checks the pinned S8.1 summary, not
the interval coefficient reconstruction. The numeric fixtures do
not prove the analytic hybrid or diamond-norm inequalities.

Keep both files and push after checking the results:

    git add evidence/s802-strengthened-bounds*
    git commit -m "evidence: validate refined analytic bounds"
    git push origin research/s8.2-mathematical-strengthening

The new tests and audit have not been executed in the authoring
environment. External expert review remains necessary.
