# S7.4 — Literature scope and operational error corollary

Review date: 2026-11-24. Baseline main:
b2df243aafd3779f60ea67eedfe092dcb1252e7d.
Status: targeted prior-art review; originality NOT established.
Two implementations have verified the same QCS-01 witness. The
quantitative corollary below is derived analytically, with its new
exact witness-norm audit pending operator execution.

## 1. Position relative to prior work

* Bavaresco et al., Simulating the quantum switch with quantum circuits
  is computationally hard, Nature Communications 16, 10216 (2025),
  https://doi.org/10.1038/s41467-025-64996-6. Theorem 3 establishes
  general-channel impossibility including the (2,2) budget using
  computer-assisted bounds. Theorem 1 gives a restricted simulation
  when one input is unitary. Their restricted output-interface scenarios
  must not be confused with restricting the input-channel family.
* Cheng, Simulating the quantum switch with quantum circuits is
  impossible, arXiv:2611.10615v1, 2026-11-07,
  https://arxiv.org/abs/2611.10615. Theorem S2.7 gives the general
  finite-budget no-go, using the identity-mixture extraction in S2.B.
* Li, Infinite or indefinite: the query cost of simulating the
  quantum switch, arXiv:2611.16229v1, 2026-11-12,
  https://arxiv.org/abs/2611.16229. Theorem 1/Lemma 6 use identity
  mixtures; Theorem 2, Eq. (10) gives an approximate-simulation
  asymptotic bound for mixtures of independently sampled unitaries.
  The explicit bound is nonpositive at d=2 for every r>=1, so it
  does not yield our positive qubit error bound. Theorem 3 is a
  separate noise discrimination problem.
* Goldin, On Random Purifications of Isometries and Channels,
  arXiv:2611.04573v1, 2026-11-03,
  https://arxiv.org/abs/2611.04573. Approximate-switch query lower
  bounds for hard channel ensembles, including identical channels.
* Comparing the quantum switch and its simulations with energetically
  constrained operations, Phys. Rev. Research 5, 023111 (2023),
  https://doi.org/10.1103/PhysRevResearch.5.023111. Related noisy
  implementation comparison, with finite-energy and environmental
  assumptions different from the independent memoryless oracle model.

Searches covered exact/approximate simulation, depolarized and noisy
unitary inputs, restricted/promised channels, adaptive causal order,
and recent finite-query no-go papers. Theorem and proof passages
of Cheng and Li were inspected in the arXiv records. Other papers
were reviewed at the level of available theorem statements or
abstracts; the search is not an exhaustive systematic review.
No matching theorem was identified in the retrieved sources.

## 2. Exact scope and non-transfer argument

The promised channels have Bloch transfer T=R/2, R in SO(3).
Their unnormalized Choi spectra are (5/4,1/4,1/4,1/4), independent
of R. The simulator knows the promise and noise strength but not
U,V. This is a full-rank, nonunitary family with a complete coherent
control-target output and input interface. The channels are
independently called, without an accessible dilation or flags.

The recent general no-go theorems do not logically imply a
promise-specific exclusion by restriction. Their identity-mixture
arguments assume a polynomial equality outside this promise.
The degree-two polynomial ||T||_F^2-3/4 vanishes on the promise,
but not on its convex hull or on its mixture with identity.
Since the padded circuit is degree at most two separately in
each repeated channel, linear spanning alone cannot extend its
equality. This does not rule out some other analytic reduction.
No priority, first-ever result, or publication-acceptance claim.

## 3. Quantitative corollary from the existing dual

Define the worst-case error of any deterministic QC-CC(2,2)
strategy C on the specified promise by

    epsilon(C) = sup_(U,V) (1/2)||C(A_U,B_V)-S(A_U,B_V)||_diamond.

This convention includes an arbitrary reference system and uses
the full four-dimensional control-target input. Twirl the entire
simulator over simultaneous conjugations of U,V. The family is
closed under this action, the switch is covariant, and the diamond
norm is convex and invariant under fixed unitary pre/postprocessing.
Therefore the twirled simulator Cbar has error at most epsilon(C).
Padding and the established type-tree and Schur reduction apply
also to Cbar: the causal equations E(X)=b_E hold exactly even
when its target links are only approximate.

The archived certificate proves

    H=E* z + sum_i L_i* Y_i >= t (j+1) I
    Delta=64t-<z,b_E>-sum_i <Y_i,S_i> > 999/1000000.

For the PSD terminal blocks X of Cbar, physical trace 64 implies

    sum_i <Y_i,L_i X-S_i> >= Delta.

Here the pairing is the real unweighted Frobenius pairing, S_i
and L_i X are unnormalized Choi matrices, and Y_i is the exact
Hermitian part of the archived dyadic switch multiplier. The root
pairing cancels because the simulator is causal.

By Holder's inequality and the normalized maximally entangled
input of dimension four,

    |<Y_i,L_i X-S_i>|
      <= ||Y_i||_infty ||J(Cbar_i-S_i)||_1
      <= ||Y_i||_F * 8 epsilon(C).

Thus epsilon(C) >= Delta/(8 sum_i ||Y_i||_F).
This is a worst-case bound over the continuous promise; the eight
fixed pairs alone are not claimed to be a hard set for arbitrary
untwirled simulators. For a covariant simulator they suffice for
the inequality. A Haar twirl can also be represented as a convex
combination in the finite-dimensional comb space.

The audit reads the exact archived Hermitian multipliers and
computes their squared Frobenius norms using rational arithmetic
on binary64 dyadics. Rational square-root upper bounds follow
by integer square root: (floor(D sqrt(q))+1)/D, D=10^6.
The coarse gate requires sum_i ||Y_i||_F < 3. If it passes,

    epsilon(C) > 999/24000000 = 333/8000000 = 0.000041625.

The actual rational bound from the per-pair norms may be stronger.
The raw dual margin is NOT itself a diamond distance.
The bound is a lower bound, not an optimal error or an observed
experimental error.

## 4. Local robustness in noise space

For r=max(|eta-1/2|,|lambda-1/2|), the half-diamond distance between
each perturbed channel and its center counterpart is at most r,
because the channel family is affine in noise and any two channels
are at half-diamond distance at most one.

For a fixed padded QC-CC strategy, regard the classical choice
at each of four chronological calls as a block-diagonal oracle on
a classical label. The half-diamond distance of the two such
oracles is at most the maximum of the two channel differences.
The sequential hybrid argument and CPTP contractivity bound the
output change by 4r. This covers adaptive selection, not just fixed
orders. The switch output changes by at most 2r: replacing one
channel at a time gives a deterministic one-slot superchannel
with the other channel fixed, contractive in diamond norm.

A strategy designed for the perturbed noise can be evaluated at
the center with its internal operations held fixed. The triangle
inequality therefore gives, uniformly over all strategies,

    epsilon_(eta,lambda)(C) >= epsilon_(1/2,1/2)(C) - 6r.

For r<=1/200000, the certified coarse gate yields

    epsilon_(eta,lambda)(C) > 93/8000000 = 0.000011625.

This is a conservative closed neighborhood of the center
(eta,lambda)=(1/2,1/2), not a phase boundary or a monotonicity
claim in noise. At zero noise a unitary-specific simulation exists;
at both noise parameters one the channels are known and a direct
implementation exists. A larger exclusion region requires more
analysis. The full-rank promise does not itself imply a no-go.

## 5. Execution

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_audit_s704_qccc_error_bound.py -o addopts='' -v --junitxml=evidence/s704-qccc-error-bound-tests.xml

    python scripts/audit_s704_qccc_error_bound.py --output evidence/s704-qccc-error-bound.json

Expected 15 passing tests and QCCC_OPERATIONAL_BOUND_AUDIT_PASS.
The audit pins both 96-bit certificate blobs and the archived
report/witness SHA-256, checks the exact margin and all sector
endpoint inequalities, then computes the exact norm bound.
It does not reconstruct the interval coefficients. The corollary
depends on the archived certificates and the analytic twirl and
hybrid arguments; review independently before publication.
Neither the new tests nor the actual witness-norm audit has been
executed by the authoring environment. No historical sources
changed. No claim of novelty or external review.

## 6. Publication decision

Proceed with a scoped manuscript draft only after the bound gate
passes. Candidate title: "Finite-query obstruction to exact
simulation of the quantum switch for depolarized qubit unitaries".
Include the complete hypotheses, both verifier implementations,
quantitative lower bound (if verified), limitations, known
unitary and general-channel results, and archive commit identifiers.
Invite domain expert scrutiny of possible promise-specific prior
results or simpler proofs, especially from authors of the closest
papers. Disclose AI assistance and the operator's role. No claim
that the experiment disproves time or demonstrates practical
quantum advantage.
