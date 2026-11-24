# S6.4 — Joint adaptive causal and switch operator

Status: implementation, regression and resource probe. No optimization
or adaptive feasibility certificate.

S6.3 reported 54 passing tests, including labelled-history aggregation
and numerical SU(2) covariance checks. Use the complete six-leaf
adaptive tree and the existing chronological switch kernels. Reuse
the MIX cache builder without invoking its homogeneous causal map.

## Linear and affine contracts

Define M(X)=(E(X), sum_o L_(o,i)(X_o) for each i), with E the S6.2
prefix-eliminated tree map. Its RHS b=(b_E,S) has I_P at the root,
zero at every other history, and one switch target per test pair.
The residual is M(X)-b. It is not the homogeneous MIX residual.

For unweighted real Frobenius dual coordinates (z,Y),
H_o = (E* z)_o + sum_i L_(o,i)* Y_i. The root dual contributes to
every leaf through the shared-prefix adjoint. In twice-spin coordinates,
the reduced root RHS is I_2 in spin-label 1. In particular,

    beta = <z_empty[1], I_2> + sum_i <Y_i, S_i>.

The root identity multiplier contributes (j2+1)I/32 to each
terminal sector, so on the trace-64 slice its pairing is exactly 2.
This supplies a normalization cross-check and a gauge direction for
the future dual search. Dropping the root RHS while keeping its
adjoint would give an invalid separation margin.

For a common exact shift t and H_(o,j2)-t(j2+1)I >= 0 for all
36 sectors, 64t-beta>0 would contradict feasibility. S6.4 does
not construct such a witness.

## Tests and resource limits

14 new cases at three representative pairs cover cache limits,
zero linear output and affine RHS, each single active leaf, MIX
embedding, an input-control-dependent adaptive decomposition,
arbitrary Hermitian joint adjoint, root identity gauge, shared
switch adjoint, malformed duals and missing leaves. The adaptive
fixture has non-MIX branch flows but its aggregate external channel
is depolarizing; it is not evidence of strict separation of the
externally realizable channel classes.

Default eight pairs reuse the 206,389,248-byte kernel payload
(196.828125 MiB). The configured cap is 384 MiB of kernel payload,
not a hard process RSS limit. The probe checks available memory
with 1024 MiB additional headroom, reports a sampled RSS snapshot,
and does not launch an optimizer. The bypass is a valid causal
fixture, not a switch solution; its switch residual need not vanish.
The probe also checks an arbitrary Hermitian joint pairing.

Run:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest tests/test_qcs01_qccc_tree.py tests/test_qcs01_qccc_causal.py tests/test_qcs01_qccc_reductions.py tests/test_qcs01_qccc_operator.py -o addopts='' -v --junitxml=evidence/s604-qccc-joint-tests.xml

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/run_qcs01_qccc_operator_probe.py --run-probe --pairs 8 --cache-limit-mib 384 --output evidence/s604-qccc-operator-probe.json

Expected: 68 tests, QCCC_OPERATOR_PROBE_PASS, optimizer_calls=0.
No new tests or probe executed in the authoring environment. Previous
hash-bound sources remain unchanged. QC-CC and QCS-01 UNKNOWN.
Independent mathematical review is pending.
