# S6.6 — Rigorous adaptive QC-CC certificate

The operator's S6.5.3 numerical replay reports raw margin
0.0019999999999998908, normalized margin 0.0022381049074550736,
and verified origin and fixed switch multiplier. This is a numerical
candidate, not yet a proof.

For the six terminal histories and all six Schur sectors, reconstruct
H=E* z+L* Y using interval arithmetic, with exact dyadic interpretation
of the archived entries and exact algebraic Hermitianization.
The adaptive adjoint uses the shared-prefix reverse sweep, with
rational irrep ratios. The RHS pairing beta includes the trace of
the root multiplier and the single shared switch target. The finite
eight pairs are necessary conditions after the universal SU(2)
reduction. No assumption that the finite set is Haar invariant is needed.

Propose a common dyadic shift t halfway between beta/64 and the
numerical spectral floor. The proposal is not a bound. Accept only
if every H[o,j2]-t(j2+1)I is positive definite by interval congruence
and the exact outward-rounded lower bound on 64t-beta is positive.
Then a feasible PSD trace-64 strategy would imply beta >= 64t > beta,
a contradiction. This excludes QC-CC(2,2) for independent memoryless
qubit queries at eta=lambda=1/2 and the full coherent CT switch,
conditional on the established type-history and SU(2) reductions.
QCS-01 EXCLUDED means only that scoped feasibility question is false.

The verifier runs in a monitored child, uses the frozen eight pairs,
replays the numerical provenance chain without optimization, and binds
input and source hashes. Its sampled watchdog is not a hard OS RSS cap.
A failed enclosure, timeout or memory termination is inconclusive.
Use two precisions as a reproducibility check, not independent proofs.

Run 14 regression tests (FLINT required; skipped tests do not count):
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_ball_certificate.py -o addopts='' -v --junitxml=evidence/s606-qccc-certificate-tests.xml

Then run at 96 and 160 bits with distinct output paths:
    OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_qccc_ball_certificate.py evidence/s653-qccc-dual-polish.json --run-certification --acknowledge-high-memory-risk --precision-bits 96 --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s606-qccc-certificate-96bit.json

    OPENBLAS_NUM_THREADS=1 python scripts/verify_qcs01_qccc_ball_certificate.py evidence/s653-qccc-dual-polish.json --run-certification --acknowledge-high-memory-risk --precision-bits 160 --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s606-qccc-certificate-160bit.json

The authoring environment has not executed these tests or certificates.
Preserve all source reports, witness archives and worker logs.
Independent review of the mathematical reductions and novelty remains
pending. No general finite-query impossibility, operational advantage,
diamond bound or claim about the existence of time is established.
