# S5.4.2 — Verified warm-start continuation

The intensive replay reported a signed numerical margin -0.0909179893,
raw margin -0.0663962968, causal maximum 0.00620310 and switch maximum
0.62003243. No positive margin or causal feasible solution was found.

Reuse the archived final PSD trace-slice iterate and the best archived
causal multipliers as a heuristic seed. Retain the prior best direction
in the candidate pool; the best normalized margin cannot get worse
apart from numerical roundoff. This is not an exact checkpoint restart
because S5.4 did not save final multipliers and penalty state.

Start rho=10 and cap at 100, rather than immediately enforce a very high
penalty. Keep the same eight pairs and original objective. This is an
experimental choice, not a convergence guarantee. Report the full history
and stop by the soft deadline. A large switch residual is not a proof.

    OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_mix_augmented.py tests/test_qcs01_mix_continuation.py -o addopts='' -v

    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_continuation.py --resume evidence/s504-mix-intensive.json --pairs 8 --outer 20 --inner 300 --rho 10 --rho-max 100 --max-seconds 1800 --output evidence/s542-mix-continuation.json

    OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_mix_continuation.py --verify evidence/s542-mix-continuation.json --output evidence/s542-mix-continuation-replay.json

Origin is replayed at load; output replay checks its own provenance and
witness, not the origin history. Both scripts/modules from S5.4 remain
unchanged; keep origin files alongside new archives. Six old tests plus
one new test remain to be run locally. No MIX feasibility claim.
