# S8.6c — Prior-art transfer and fixed-noise promise

Internal analytic investigation; novelty and external validation remain open.
Baseline: 85137e153a938d70ad891aefebad463348d85991.
No historical certificate, witness or proof implementation is modified.

## 1. Sources and scope

Target: complete control-target switch, deterministic QC-CC, at most two
independent memoryless uses of each of two unknown qubit channels. The
promise P_r consists of unital channels with Bloch matrix T=r R, R in
SO(3), r=1/2 (depolarizing probability 1-r). The two boxes vary independently.

Primary sources consulted 25 November 2026:

- Bavaresco et al., Nature Communications 16, 10216 (2025),
  https://doi.org/10.1038/s41467-025-64996-6, Theorems 2 and 3.
- Caisheng Cheng, arXiv:2611.10615v1, 7 November 2026,
  https://arxiv.org/abs/2611.10615, Section S2.B, Corollary S2.2,
  Theorem S2.4 and Theorem S2.7.
- Dantong Li, arXiv:2611.16229v1, 12 November 2026,
  https://arxiv.org/html/2611.16229v1, Theorem 1, Section 3.1
  (Lemma 6), Section 3.2 (Proposition 7), and Theorem 2, Eq. (10).

The original Bavaresco Theorem 3 includes (2,2) on general channels.
Theorem 2 concerns a different promise and one use of the unitary box.
Neither statement alone implies infeasibility on P_r x P_r. Cheng and
Li establish unrestricted exact finite-query obstructions. Li's
approximation result concerns general channels (including a family
of random mixtures of unitaries); its explicit Eq. (10) is nonpositive
at d=2 for every integer mixture size >=1 and q>=0. Its noise
discrimination theorem is a different task, not a simulation bound
for P_r. These observations are not an exhaustive literature search.

## 2. Exact obstruction to the published coefficient-extraction step

Pad a hypothetical simulator to M,N calls of the two types. Its output
is separately multilinear in individually named slot Choi matrices.
Cheng S2.2 and Li Lemma 6 assume exactness when every A occurrence
is filled with (1-x)Id+x A, and every B occurrence with (1-y)Id+y B.
Equating polynomial coefficients yields the physical average retaining
one occurrence per type and filling the others with Id. The target of
this average has a switch term of weight 1/(MN). Their subsequent
one-use obstruction is not in question here; its premise is missing.

For the fixed-noise promise, even A with R=I gives a counterexample:
the mixture Bloch matrix is [(1-x)+xr]I, not r times a rotation for
0<x<1 and 0<r<1. Replacing Id by D does not fix the issue: the resulting
matrix is xrR. More generally P_r has no nontrivial line segment.
For T0 != T1 in P_r,

    ||(1-x)T0+xT1||_F^2 = 3r^2-x(1-x)||T0-T1||_F^2.

Thus no nonconstant affine path in P_r can provide the missing
identity-mixture equalities. A physical selected-pair average can
still be constructed, but its equality to the diluted switch does
not follow from the restricted premise. This is a failure of the
published transfer argument, not a refutation of either preprint.

## 3. Full quadratic restriction kernel

For r>0, consider real polynomials of degree <=2 in the nine real
entries of T. The dimension before restriction is 1+9+45=55.
After restriction to P_r the dimension is exactly 35, leaving a
20-dimensional kernel.

Proof. Write q=(w,x,y,z), N=w^2+x^2+y^2+z^2. For nonzero q let
R(q)=M(q)/N where M is the usual homogeneous quadratic quaternion
rotation numerator. The ten polynomials N and the nine entries of
M form a basis of all homogeneous quadratics in four variables:
diagonal combinations recover the four squares, symmetric sums
recover xy,xz,yz, and antisymmetric differences recover wx,wy,wz.
Upon substituting T=r M/N and multiplying by N^2, the degree<=2
polynomial space maps onto all homogeneous quartics in four variables,
because the products of the ten quadratic basis elements span all
quartics. Multiplication by nonzero constants r or r^2 does not
change this span. A homogeneous quartic vanishing at every nonzero
real q is identically zero, so the restriction rank is
binom(7,3)=35. Rank-nullity gives 20.

Explicit basis of relations:
- T^T T = r^2 I and T T^T = r^2 I give 12 scalar symmetric
  equations with one shared trace equation, hence 11 independent.
  The row and column off-diagonal monomials are distinct;
  among the diagonal equations the only dependence is the trace.
- cof(T)=r T gives nine more equations. Their linear terms are
  independent, and none can be a linear combination of the preceding
  equations, which have no linear part.

These 20 independent relations span the entire degree<=2 kernel.
Here cof(T) is the cofactor matrix (not its transpose); for
orientation-preserving orthogonal R, cof(R)=R. In particular,
degree-one terms can cancel degree-two terms on the promise.
For two independent boxes and bidegree <=(2,2), the restriction
is the tensor product of the single-box maps: rank 35^2=1225,
domain dimension 55^2=3025, kernel dimension 1800. The space concerns
unital Bloch matrices; it is not the full general CPTP affine space.

This blocks a purely algebraic extension based only on degree and
agreement on the promise. It does not rule out identities deriving
from additional causal/PSD constraints specific to a switch simulator.

### Physical counterexample to a generic extension principle

Prepare two normalized Choi states of a qubit channel using two calls.
Measure SWAP on the two Choi registers, then output a classical bit
with probability p=(1+Tr(rho_J^2))/2 for the symmetric outcome.
This is a deterministic, ordinary two-query procedure. For a unital
channel rho_J=J/2, its purity is (1+||T||_F^2)/4 by Pauli orthogonality.
At r=1/2 the purity is 7/16 and p=23/32, independent of R.
A second procedure simply outputs a bit with that fixed probability
and uses no informative calls (dummy padding is possible). These
two physical procedures agree on all P_(1/2), but differ at D:
the SWAP procedure gives 5/8, a difference of 3/32.

Thus even physical finite-query output maps need not be uniquely
determined off the promise. The example is NOT a switch simulator
or a counterexample to its exclusion.

## 4. Finite-query deterministic encoding rigidity

Lemma. Let K be a convex set of channels (or tuples of channels),
and let a fixed deterministic finite-query circuit map each element
of K to an unflagged qubit channel F(C) in P_r with a fixed r>0.
Then F is constant on K.

Proof. For any two inputs C0,C1 in K, substitute the affine channel
path C(s)=(1-s)C0+sC1, 0<=s<=1, in all calls. For tuples use the
componentwise affine path. With bounded query count, each output
Choi entry is a polynomial in s: sum over the instrument tree,
or pad to a fixed number of named slots and use multilinearity.
The circuit is fixed; classical decisions are included in its
unconditional output, with no postselection/renormalization.
The real Bloch entries t_ij(s) are consequently real polynomials.
The promise gives sum_ij t_ij(s)^2=3r^2 on an interval and hence
as a polynomial identity on the real line. If the maximum degree
were m>=1, the coefficient of s^(2m) would be the positive sum
of squares of all leading coefficients at degree m, a contradiction.
Thus every t_ij(s) is constant. The translation is zero by unitality,
and trace preservation fixes the remaining Pauli-transfer entries.
Therefore F(C0)=F(C1); the endpoints were arbitrary. QED.

The same proof works for finite-dimensional fixed-Hilbert-Schmidt-norm
output Choi families by realifying Hermitian entries. The assumption
that F(C) is the actual unconditional, deterministic channel in the
promise is essential. The lemma rules out a nonconstant standalone
finite-query deterministic black-box encoder of arbitrary qubit
channels (or all unital channels) into P_r. In particular, feeding an
arbitrary channel through such an encoder before each promised call
cannot transfer the unrestricted no-go while preserving information.

It does NOT exclude postselected encoders, correlated/flagged
ensembles whose individual conditioned channels lie in P_r,
joint reductions using extra side information, or a decoder that
also calls the original boxes. A polynomial conditional instrument
divided by its success probability need not remain polynomial.
The lemma neither proves our switch exclusion nor exhausts possible
indirect reductions. It is a separate mathematical observation;
its own novelty is not claimed.

## 5. Additional model distinction: exact noise inversion

For 0<r<1 each promised channel has positive definite Choi matrix.
A finite fixed-slot CP output process has a Choi contraction with
a positive definite product of slot Choi matrices (up to transpose).
If B is that product, c I <= B <= C I for positive scalars c,C.
The CP contraction output is then bounded between c and C times
the output with identity slot operator, and has exactly its support.
This holds also for a sum of fixed-order CP branch contractions.
Consequently the support of the unconditional output Choi is fixed
across all full-rank input pairs. The same conclusion holds for
a nonzero trace-decreasing branch if its CP contraction is fixed.
Exact recovery of a varying unknown unitary channel (rank-one
Choi with varying support) is impossible by this route. This
does not exclude general full-rank target transformations, nor
grant access to a hidden unitary Kraus branch or a dilation.

## 6. What remains open

The published coefficient-extraction step cannot be invoked on the
fixed-noise promise, and the generic polynomial extension and
unflagged deterministic encoding routes above are explicitly blocked.
No valid derivation from the examined results was found by these
routes. Other indirect reductions, especially those exploiting
positivity or the detailed switch target, are not excluded.
The general no-go theorems have wider channel and budget quantifiers;
ours addresses a narrower input set, so neither statement should
be described as a wholesale strengthening of the other.

The accompanying exact symbolic audit independently checks the
rank and relations for r=1/2; it does not implement the published
no-go proofs or certify any claim of priority. External human
review and a broader systematic literature search remain necessary.
