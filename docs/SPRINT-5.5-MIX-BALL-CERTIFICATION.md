# S5.5 — Rigorous common-dual interval certification

The S5.4.3 numerical replay reports raw margin +0.0019999999999998908,
normalized margin +0.0020809397934589717, and shared switch pairing
beta=-0.5881223791203862. This is a candidate, not a proof.

For each order and twice-spin label k, reconstruct
H[o,k] = C*(z[o])[k] - <z[o],b_c>(k+1)I/64 + sum_i L[o,i]*(Y_i)[k].
Use the same shared Y across all six orders. The scalar RHS is beta
only; the causal normalization correction appears in each H, not in
beta. No FO 1/sqrt(8) factor applies: archived MIX multipliers are
already in unscaled real Frobenius coordinates.

The verifier reconstructs exact noisy Choi matrices, CG coefficients,
switch target and chronological link contractions using Arb. It
proposes one dyadic t from the numerical spectral floor and interval
beta midpoint. It verifies all 36 strict PSD congruences
H[o,k]-t(k+1)I > 0 and a strictly positive lower endpoint for
64t-beta.upper(). For any global trace-64 mixture satisfying the
necessary equations these imply beta >= 64t > beta, a contradiction.

Expected margin near 0.001 if the candidate certifies. Not guaranteed.
All six orders are reconstructed sequentially to avoid retaining six
full interval block families. No optimizer calls. Numeric origin
replay is required for provenance; the exact inequalities, not the
numerical replay, justify the certificate. The watchdog is sampled,
not a hard RSS cap. Preserve distinct output names and worker logs.

Tests (10 cases; includes three full four-slot link checks at one
unequal-channel pair, three homogeneous causal adjoints, synthetic
acceptance gates, missing-order rejection and worker CLI guard):

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_mix_ball_certificate.py -o addopts='' -v

Run after tests pass:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_qcs01_mix_ball_certificate.py evidence/s543-mix-dual-polish.json --run-certification --acknowledge-high-memory-risk --precision-bits 96 --rss-limit-mib 4096 --wall-limit-seconds 1800 --output evidence/s505-mix-certificate-96bit.json

Repeat at 160 bits with a distinct output path if successful.
Keep the polished report/dual NPZ and continuation report/NPZ
available for numerical provenance replay.

MIX_EXCLUSION_CERTIFIED would exclude universal MIX at the fixed noise
point conditional on the established SU(2)/causal reduction and sound
interval implementation. QC-CC and QCS-01 remain UNKNOWN.
No new tests or full certification have been executed in the
authoring environment. No historical hash-bound sources were edited.
