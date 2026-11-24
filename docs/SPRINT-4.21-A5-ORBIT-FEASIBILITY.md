# Sprint 4.21 — Exact A5 orbit compression and bounded ABAB feasibility assembly

Official initial noise point: eta=lambda=1/2 (Scientific Spec v0.2.1). Start with ABAB; the operators also accept the six independent FO orders.

## Exact mathematical reduction

For a covariant comb X, let R_X(A,B)=L_X(A,A,B,B)-SW(A,B). For simultaneous target conjugation by V, the established SU(2) covariance implies R_X(VAV†,VBV†)=D(V)R_X(A,B)D(V)†, where the channels here denote conjugated channels and D is the external CT Choi action. Thus exact zero is invariant along diagonal conjugation orbits.

The full 60x60 A5 product grid includes the certified frozen 35x35 exact-equality basis. There are exactly 77 orbits of the diagonal A5 conjugation action on ordered pairs. Burnside's lemma: (60^2 + 15*4^2 + 20*3^2 + 24*5^2)/60=77, using A5 centralizer sizes. The implementation constructs the exact group multiplication/conjugation table over Q(sqrt5), records an orbit owner and a conjugator for every ordered pair, and independently checks the Burnside count and coverage. Consequently, **for the SU(2)-invariant comb representation, with fixed eta,lambda<1 and the existing exact basis proof, all 77 representative equalities are equivalent to the universal exact equality**. This is not a reduction for approximate minimax without additional bounds.

## Engineering

The full equality operator is streamed: forward, adjoint, residual, and causal joint residual/adjoint operate on six spin sectors. The external Choi has 256 real Hermitian coordinates per pair; 77*256=19,712 raw real equality coordinates, not an independence claim. The explicit dense real matrix would require 42,378,592,256 bytes (~39.5 GiB), before solver overhead. Shared control-independent complex kernels require ~4.10 MiB per pair; only one is constructed at a time. Kernels are not generally sparse, and no thresholded entries are dropped. The causal maps remain sparse.

The complete mathematical PSD/causal/orbit system is exposed as a lazy operator. A **separate restricted conic builder** integrates six PSD variables and all causal equations with up to eight scalar equality cuts obtained from the true adjoint. Every cut is necessary, not sufficient; no full orbit conic matrix is assembled. Canonicalization of this relaxation is opt-in in an isolated child, under sampled RSS/time monitoring; no solver invocation in this sprint. A feasible relaxation is not a feasible switch comb; infeasibility would require independently verified dual evidence.

## Commands

From repository root with the environment activated:

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_orbit_system.py -o addopts='' -q
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_orbit_system.py --order ABAB --eta .5 --lam .5
    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_orbit_system.py --probe-pairs 2 --output evidence/s421-abab-probe.json

Optional separate canonicalization (only after tests pass and memory is available):

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_fo4_orbit_system.py --canonicalize-cuts 1 --acknowledge-high-memory-risk --rss-limit-mib 4096 --wall-limit-seconds 300 --output evidence/s421-abab-one-cut-canon.json

The preflight uses the existing exact basis certificate, not a recomputation. The 77-orbit count was independently confirmed using SciPy's numerical icosahedral rotations, but the full Python repository integration and optional CVXPY canonicalization still require execution on the Mac. No feasibility result, primal witness for the switch, or dual certificate is claimed. QCS-01 UNKNOWN.
