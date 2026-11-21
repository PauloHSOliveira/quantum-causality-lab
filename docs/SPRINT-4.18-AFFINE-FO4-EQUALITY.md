# Sprint 4.18 — Lazy affine FO4 equality oracle

For each order and channel pair, PairOperator.forward(X) evaluates the linear output map from Schur-sector comb variables to external 16×16 Choi. PairOperator.target is the independent switch target; PairOperator.residual(X) = forward(X)-target. The complex Hilbert–Schmidt adjoint is PairOperator.adjoint(Y) using the existing matrix-free link kernel. The adjoint relation is tested numerically against a complex dual probe.

Each exact equality contains 256 complex raw entries (Hermiticity makes many redundant); the 35×35 basis gives 313,600 raw complex entries per FO order. equality_inventory() reports these as upper counts, not rank, and explicitly states that full pair constraints and FO SDP have not been materialized.

Run: OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_pair_operator.py -q
Then: OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_pair_oracle.py

This is a per-pair oracle, not a 1,225-pair memory-aware conic optimizer. No PSD/causal constraints are automatically enforced by the oracle itself; they must be imposed separately. QCS-01 UNKNOWN.
