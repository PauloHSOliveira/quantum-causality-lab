# S6.7 — QCS-01 conditional computer-assisted exclusion

## Scoped result

No deterministic QC-CC strategy with at most two independent memoryless
queries per unknown qubit channel can universally and exactly realize
the coherent CT-to-CT quantum switch for A=(Ad_U+D)/2 and
B=(Ad_V+D)/2, for all independent U,V, conditional on the established
type-history and SU(2) reductions and the interval implementation.
This is a restricted promise and query budget, not a general
finite-query impossibility theorem.

The operator supplied two successful interval reports (96 and 160 bits).
Each checks all six sectors of all six terminal histories using one
common exact dyadic shift t=-294628837633219/2^55.
The archived RHS includes the causal root. Every congruence row lower
endpoint is strictly positive. Exact reported and recomputed margins:
- 96 bits: 79228162514249606251798871 / 2^96.
- 160 bits: 1461501637330631172912651775455501224600629417 / 2^160.

Both are strictly greater than 999/1000000. The reports bind the
same polished witness and source hashes. They are repeated precision
checks of the same proof, not independent proofs. Excluding QC-CC
implies exclusion of MIX and FO within the same model.

## Proof outline

Padding, canonical labelled-history quotient, Haar averaging, exact
positive prefix elimination and the eight necessary link equalities
yield a PSD trace-64 problem in six terminal families. If X satisfied
M(X)=b, its dual pairing would equal beta=<y,b>. The interval
certificate gives H=M* y and H[o,j2]-t(j2+1)I positive definite for
every block. Thus beta >= 64t > beta, a contradiction.
The finite-pair constraints need not be sufficient for universal
feasibility: their necessity is sufficient for this exclusion.

## Consolidation gates

Preserve the original cold, continuation and polished reports with
their witness files, the polished replay, both interval reports,
and their worker logs. No overwrite or rerun of the successful
archives is necessary. Keep stage XML files as additional evidence.
Run the complete regression suite, including the 14 FLINT certificate
cases, without skipping any of the 105 QC-CC regression cases.
The new archive audit verifies source and witness SHA-256 hashes,
the origin chain, pinned polished report and witness, both exact
reported margins, all sector endpoint inventories and full JUnit
test inventory. It computes archive hashes for preservation; it does
not independently reconstruct the interval matrices or validate
optimization history.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest -o addopts='' -q --junitxml=evidence/s607-consolidated-tests.xml

    python scripts/audit_s607_qccc_evidence.py | tee evidence/s607-qccc-archive-audit.json

Expected QCCC_ARCHIVE_AUDIT_PASS only after all required artifacts and
successful regression results are present. The authoring environment
has not executed the new tests or audit against the actual archive.
Review mathematical reductions and exact coefficient implementation
independently before publication. Compare the restricted theorem
against the literature before claiming novelty. No diamond-distance
bound, practical speedup, physical experimental demonstration, or
claim about the existence of time follows from this certificate alone.
