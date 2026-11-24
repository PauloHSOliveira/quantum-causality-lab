# Sprint 5.1 — MIX feasibility and common dual witness (design)

Status: mathematical formulation for implementation; no MIX search or
certification has been performed. Same QCS-01 instance, eta=lambda=1/2.

## Primal model

Let sigma range over all six chronological type orders and j=0,...,5.
Introduce subnormalized positive reduced terminal blocks X_sigma,j.
Let T_sigma=sum_j (2j+1) Tr(X_sigma,j), and p_sigma=T_sigma/64.
The nonnegative probabilities are independent of U,V.

Write C(X) for the existing linear causal map with RHS b_c for a
normalized comb (same physical chronological axes for every order).
Let L_sigma,i(X) be the link at test pair i with chronological binding
for sigma, and S_i the coherent switch target.

    X_sigma,j >= 0
    sum_sigma T_sigma = 64
    C(X_sigma) - (T_sigma/64) b_c = 0     for each sigma
    sum_sigma L_sigma,i(X_sigma) = S_i   for each tested pair i

If p_sigma>0, divide by p_sigma to obtain a normalized comb; if p_sigma=0,
positivity and positive trace weights force every block to vanish.
This establishes equivalence with a convex mixture for the given
covariant model. The eliminated probabilities must not be inferred
from an individual block trace or allowed to depend on input pairs.

Haar twirling can be applied independently to each component of a
universal mixture with the same group action; equivalently twirl
the whole mixture with the same group element. Covariance of the
aggregate target preserves its universal equality; individual components
need not match the switch. Causal trace constraints and probabilities
are preserved. Thus infeasibility of even eight necessary pair equations
excludes universal MIX; feasibility there is inconclusive.

## Common dual witness on the global trace slice

Define D(X)=C(X)-(T(X)/64)b_c. Its unweighted-coordinate adjoint is

    D*(z)_j = C*(z)_j - (<z,b_c>/64)(2j+1)I.

Choose one Hermitian switch multiplier Y_i per pair, SHARED by every
order, and independent causal multipliers z_sigma. For each order,

    H_sigma,j = D*(z_sigma)_j + sum_i L_sigma,i*(Y_i)_j
    beta = sum_i Re Tr(Y_i S_i).

If an exact dyadic t satisfies H_sigma,j - t(2j+1)I >= 0 for all
36 sectors and 64t-beta>0, then any feasible mixture would satisfy

    beta = sum_sigma,j Re Tr(H_sigma,j X_sigma,j) >= 64t > beta,

a contradiction. This is the certificate criterion. Trace scaling
and the sign of the dual must be tested. Use the existing exact
Arb primitives only after deriving and testing the homogeneous
causal correction. Independent FO witnesses generally have different
switch multipliers and cannot be summed to infer MIX exclusion.

For a numerical Frank-Wolfe linear minimization oracle on the global
trace slice, minimize the smallest weighted eigenvalue across ALL
(order,spin) sectors, not the average or the sum of their minima.
Place the full trace budget in one minimizing rank-one atom.
A numerical positive margin is not rigorous until interval certification.

## Exchange symmetry

For the universal equal-noise problem, swapping A,B and conjugating
both external controls maps each order into its complement. Averaging
a universal mixture with its exchanged image preserves its aggregate
target and yields equal probabilities within each complementary pair,
with conjugate reduced combs. This can reduce universal MIX to three
representatives, but not by simply dropping three orders. The
contribution of each representative must include its transformed partner.
For finite non-swap-closed pair inventories, justify any symmetry
restriction from universal feasibility before restricting to those
pairs; an arbitrary feasible finite mixture need not be symmetric.
Start with all six orders to avoid this additional implementation
risk. Only reduce after explicit link and causal equivariance tests.

## Implementation gates

S5.2: verify homogeneous causal map/adjoint (including zero branch),
global trace-slice oracle against small dense reference and analytic
convex-mixture fixtures, and optional exchange reduction.
S5.3: cache six separate chronological link operators (8 pairs first),
benchmark and enforce memory preflight; independently verify exact
adjoint pairings, shared Y and global trace accounting.
S5.4: run bounded numerical search (same half-noise instance); save
all branch weights, multipliers and inputs; replay numerically.
S5.5: reconstruct all relevant interval blocks; certify common
positive margin or return UNKNOWN. No positive margin found is not
evidence of feasibility. A viable finite candidate requires exact
causality, PSD and a complete universal basis before claiming MIX
feasibility. A rigorous MIX exclusion would imply FO exclusion but
not QC-CC exclusion.
