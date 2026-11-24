# S7.1 — Literature and adversarial reduction review

Review date: 2026-11-24. Baseline: main commit
0a3e0cb85b00ad83beff1d7f0c21946b71230d00.
Status: internal review, not external peer review. The S6.7 result is
conditional on the mathematical reductions and certificate implementation.
Originality is not established.

## 1. Scope and comparison with prior results

QCS-01 concerns the full coherent control-target switch of two
independently unknown, memoryless qubit channels A_U=(Ad_U+D)/2 and
B_V=(Ad_V+D)/2, for all U,V, at a budget of at most two calls each.
D is the completely depolarizing channel. There is no postselection,
access to a dilation, knowledge of U,V, or memory in the black boxes.

* Wechs, Dourdent, Abbott and Branciard, PRX Quantum 2, 030335 (2021),
  corrected arXiv v3 (2023), Proposition 5, equations 30–31:
  https://arxiv.org/html/2101.08796v3
  https://doi.org/10.1103/PRXQuantum.2.030335
  https://doi.org/10.1103/PRXQuantum.4.030901
  Provides the positive history-flow characterization used here.
* Bavaresco et al., Nature Communications (2025),
  https://doi.org/10.1038/s41467-025-64996-6
  Gives general-channel query obstructions, including the (2,2)
  budget; also distinguishes restricted simulation scenarios and
  unitary inputs. General-channel impossibility alone is not a
  promise-specific obstruction.
* Cheng, Simulating the quantum switch with quantum circuits is
  impossible, arXiv:2611.10615, submitted 2026-11-07:
  https://arxiv.org/abs/2611.10615
  Theorem 1 and S2.2 address arbitrary CPTP inputs and arbitrary
  finite budgets. Its mixture-coefficient argument assumes equality
  on mixtures with the identity.
* Li, Infinite or indefinite: the query cost of simulating the
  quantum switch, arXiv:2611.16229, submitted 2026-11-12:
  https://arxiv.org/abs/2611.16229
  Theorem 1 and Lemma 6 use identity mixtures; Theorem 2 concerns
  approximation for general channels, including a larger family
  of mixed-unitary channels; Theorem 3 concerns a different
  noise-model discrimination task.
* Goldin, On Random Purifications of Isometries and Channels,
  arXiv:2611.04573, submitted 2026-11-03:
  https://arxiv.org/abs/2611.04573
  Gives asymptotic approximate-switch query lower bounds, including
  identical channels, rather than this fixed qubit promise.

These are targeted literature checks, not a systematic exhaustive
review or verification of the preprints' proofs.

## 2. Why the general no-go does not immediately subsume QCS-01

Universal exactness on all CPTP channels implies exactness on the
promise, but nonexistence on all CPTP channels does not logically
imply nonexistence on the promise. A promise-specialized simulator
need not work outside its domain.

In Bloch coordinates T=R/2 with R in SO(3). Thus

    T^T T=I_3/4,   p(T)=||T||_F^2-3/4=0.

The known channel A_I has T=I_3/2. Its equal mixture with the
identity has T=3I_3/4 and p(T)=15/16, outside the promise.
Moreover, averaging the four half-scaled Pauli rotations gives
T=0 (D), for which p(T)=-3/4. This demonstrates that the promise
is not closed under convex mixing and that polynomial equality
on the promise cannot in general be extended to its convex hull
merely from linear spanning. The circuit is separately multilinear
in labelled slots but quadratic in each repeated channel.

This counterexample is to a proposed algebraic inference, not
a counterexample simulator. It does not rule out a different
analytic reduction using positivity, the specific target, or
promise-specific identities. No priority or novelty claim follows.

## 3. Adversarial review of the reduction

* Padding: store the final intended output; dummy independent CPTP
  calls with discarded outputs do not change that output. This relies
  on the memoryless oracle assumption.
* Labelled histories: Proposition 5 gives the required necessary
  PSD prefix flows. Chronological relabelling followed by summing
  over each type-history fiber preserves each flow equation, since
  child fibers partition the extensions. For exclusion only the
  necessary forward direction is required; the canonical converse
  is not needed.
* Positive prefix elimination: tracing the output identity in a
  prefix flow fixes the prefix to half the partial trace of its
  children sum. Recursion therefore preserves positivity. Tracing
  all flows gives total physical trace 4*2^4=64.
* Haar averaging: the promise is closed under simultaneous
  conjugation, unlike under mixtures. Rotating the whole simulator
  with the appropriate external dual action, then averaging, preserves
  the exact universal target. This reduction precedes the finite
  pair constraints; finite-grid invariance is not assumed.
* Finite pairs: any universal simulator would satisfy the eight
  necessary equalities. Infeasibility of those constraints in the
  correctly reduced class suffices. Completeness of the grid or an
  A5 spanning claim is unnecessary.
* Separation: in unweighted coordinates beta includes the root
  pairing. PSD blocks and the weighted trace imply beta>=64t if a
  feasible simulator exists. The certified strict reverse inequality
  contradicts it. The congruence basis need not be exactly unitary:
  positivity of U^*HU for square U implies full rank and positivity
  of H. Floating eigensolvers propose a basis only.

No logical obstruction was identified in these inspected steps.
This does not verify every coefficient, exact Choi contraction,
Schur convention, or software dependency. In particular the
interval link reconstruction and the basis/partial-trace coefficients
still require a genuinely separate implementation or expert review.

## 4. Alternative assembly of the adaptive adjoint

Let E be the linear prefix-eliminated tree map (before subtracting
the root RHS), C the corresponding fixed-order chain map, and i_h
the injection of a terminal matrix into leaf h only. With
all other leaves zero, E i_h is precisely C embedded at the five
prefixes of h; off-path residual families vanish. This follows
by induction from the bottom-up recovery equations.

Consequently

    (E* z)_h = C* (z_empty,z_h[:1],...,z_h[:4]).

The chain adjoint here is the original nonhomogeneous fixed-order
linear adjoint, NOT the MIX homogeneous adjoint. The multipliers
are still shared by the tree; this identity cannot justify optimizing
six independent copies. Root normalization is subtracted only once
in the dual RHS.

The audit reconstructs the archived shared-tree causal adjoint and
the alternate chain-by-chain adjoint with interval arithmetic. It
checks all 36 sectors and 1,612,416 complex matrix entries: the
difference enclosures must contain zero and have absolute upper
bound below 2^-50. It binds the certified witness and source hashes.
This is an alternate assembly check; overlap is not a proof of
exact equality without the algebraic identity above. Both paths
reuse the same trace primitives and basis. It neither reconstructs
the links nor certifies novelty or a new exclusion.

Run locally (FLINT required; no skips):

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_audit_s701_qccc_leaf_paths.py -o addopts='' -v --junitxml=evidence/s701-qccc-review-tests.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/audit_s701_qccc_leaf_paths.py --precision-bits 96 --output evidence/s701-qccc-leaf-path-audit.json

Expected six passing tests and QCCC_LEAF_PATH_AUDIT_PASS. Neither
has been executed in the authoring environment. No prior proof source
is modified. Do not upgrade the scientific review flags on this basis.

## 5. Remaining gates

S7.2: separate reference construction of Schur basis, causal
partial-trace coefficients, Choi link and target; validate the same
witness using independently implemented coefficient generation.
S7.3: check the complete certificate from a clean environment,
document reproducibility, request external mathematical review.
S7.4: extend the literature search, check promise-specific simulation
and no-go results, settle contribution scope before drafting a paper.
A rigorous worst-case approximation-error corollary from the archived
dual is worth investigating after these gates.
