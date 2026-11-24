# Sprint 5.3 — Six-order MIX joint operator

S5.2 operator validation: 13/13 tests passed. The new module implements
the half-noise S5.1 model with unscaled real Frobenius coordinates,
one shared switch target, and distinct homogeneous causal maps for
all six branches. Terminal keys use twice-spin; each link conversion
to integer spin is explicit. The switch target is subtracted once.

Eight-pair kernel payload: 206389248 bytes (196.83 MiB).
This is coefficient payload only, not a hard RSS limit.
The default 384 MiB cache cap is checked before construction and
against measured kernel bytes. The opt-in probe requires an extra
1024 MiB of available-memory headroom; RSS is a snapshot, not a peak.

Validation:

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_mix_cone.py tests/test_qcs01_mix_operator.py -o addopts='' -v

Expected 26 tests (13 new). Three actual orbit pairs, including
unequal channels, exercise all six chronological links; randomized
joint adjoint and shared-dual checks use the full four-slot layout.

    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_operator_probe.py --pairs 8 --cache-limit-mib 384 --run-probe --output evidence/s503-mix-operator-probe.json

Expected MIX_OPERATOR_PROBE_PASS, zero optimization calls, trace 64,
small numerical adjoint/causal residuals. Nonzero switch residual is
expected for uniform bypass, not a proof of infeasibility. All
new tests and probe remain to be executed by the operator.

S5.4 will add a bounded numerical common-dual search on the global
trace slice. No search or MIX exclusion is claimed by this sprint.
No historical FO sources were modified.
