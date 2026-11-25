# S8.3 — Pair provenance and frozen-witness sensitivity

Status: implementation pending local execution. No new certificate claimed.
Baseline 53346825ffd34268e7cc3eb1bb5ca924e6f188e8. All historical proof
sources and witnesses remain unchanged.

## 1. Exact provenance

The original selection is not an optimization over pairs. The 60
exact icosahedral rotations are sorted by the canonical rational
coefficient pairs in Q(sqrt(5)). Ordered pairs are visited
lexicographically; the first uncovered pair becomes the representative
of its simultaneous conjugation orbit. Burnside's lemma gives
(3600 + 15*16 + 20*9 + 24*25)/60 = 77 orbits.

The original pair_selection in qcs01_fo4_fw.py chooses integer
linspace indices from zero to 76. For eight pairs these are
0,10,21,32,43,54,65,76. The audit compares the exact integer rule
floor(76*k/(n-1)) with the production function for n=4,6,8,10,
and requires the archived eight-pair report to match exactly.
It records the pairs and orbit sizes, exact rotation orders,
commutation of the associated channels, identity/equal-channel
cases, relative rotation order and exact traces in Q(sqrt(5)).
No choice is made using a dual objective or optimizer seed.
The chosen count of eight was a computational-budget decision;
no optimality or minimality of the selection has been established.
The four-, six- and ten-pair linspace selections need not be nested.
The audit describes them; it does NOT certify them.

## 2. Fixed-witness sensitivity

Let z and Y_i be the original archived causal and switch duals.
For a subset I of the original eight pairs retain z and Y_i
unchanged and omit the other terms:

    H_I = E* z + sum_(i in I) L_i* Y_i
    beta_I = <z,b_E> + sum_(i in I) <Y_i,S_i>.

The same trace-slice separation inequality applies if all 36
blocks of H_I - t_I (2j+1) I are PSD and 64 t_I - beta_I > 0.
The root pairing is counted once. The subset norm denominator
is computed exactly from the retained dyadic multipliers.
A passing subset yields a new conditional exact exclusion and
a worst-case half-diamond lower bound using the same twirl
argument. It cannot prove that the subset has minimum cardinality.

The study predeclares eleven cases: all eight, eight leave-one-out
subsets, a four-pair subset with indices 0,2,4,7 and a six-pair
subset with indices 0,1,2,4,5,7 (zero-based positions within the
original eight). These are NOT the new linspace selections.
Use the historical shift for the baseline; for each proper
subset propose a dyadic near (beta_I upper + 10^-6)/64.
This is a conservative positive-margin proposal, not an
optimized spectral floor. Test every shifted block using the
S7.3 interval Cholesky/congruence gate. Stop checking a case
on its first failure. Reuse the eight interval link terms
within each sector, rather than building a full dense SDP or
reconstructing all coefficients separately for every subset.

A failed test means UNKNOWN for that subset with this witness
and proposed shift. It does not establish feasibility, necessity
of the removed pair, minimality of eight, or impossibility of
finding another witness. Even a passing subset may have a weaker
operational bound due to the deliberately conservative shift.
The study is not a comparison of optimized dual margins. Feasible
sets are monotone under nested constraints, but raw dual margins
of separate numerical runs are not inherently comparable.

## 3. Execution

Activate the existing Python environment and use a fresh output
path. Tests and exact selection audit first:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_s803_pair_sensitivity.py -o addopts='' -v --junitxml=evidence/s803-pair-tests.xml

    python scripts/audit_s803_pair_selection.py --output evidence/s803-pair-selection.json

Expected 15 tests, S803_PAIR_SELECTION_AUDIT_PASS. Then run the
single guarded study (all eleven cases in the same reconstruction):

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_s803_pair_sensitivity.py --mode full --precision-bits 96 --rss-limit-mib 4096 --wall-limit-seconds 1800 --acknowledge-high-memory-risk --output evidence/s803-frozen-dual-sensitivity.json

The shared verifier lock, available RAM preflight, sampled RSS
and wall watchdog apply. The worker has its own process group;
an interruption kills and joins it. The watchdog is not a hard
OS cap. Follow the worker log from a separate terminal. The
baseline must pass all 36 blocks; S803_FROZEN_DUAL_SENSITIVITY_PASS
means that the baseline was recertified and all declared subset
cases were classified, not that any proper subset passed.
The archived all-eight bound remains valid independently.
No optimizer runs. Preserve the log even when inconclusive.

    git add evidence/s803-pair-tests.xml evidence/s803-pair-selection.json evidence/s803-frozen-dual-sensitivity.json
    git add -f evidence/s803-frozen-dual-sensitivity.worker.log
    git commit -m "evidence: audit deterministic pair selection and fixed-dual sensitivity"
    git push origin research/s8.3-pair-sensitivity

Review logs for private local paths or identifiers before pushing.
The tests and study have not run in the authoring environment.

## 4. Follow-up decision

S8.3a documents provenance and measures sensitivity of the existing
witness. If proper subsets are inconclusive, an optional S8.3b
can perform separately budgeted searches with new multipliers
on 4/6/8/10-pair selections, or attempt to improve the operational
dual ratio. A positive numerical candidate would need its own
rigorous certificate. Neither more pairs nor a longer optimization
guarantees a stronger normalized bound. Decide whether the cost is
justified after the first study; publication of the current
eight-pair result does not require demonstrating minimality.
No novelty or external independent review is claimed.
