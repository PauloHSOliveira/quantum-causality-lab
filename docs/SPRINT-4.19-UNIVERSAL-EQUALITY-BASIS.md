# Sprint 4.19 — Exact universal equality versus the frozen 35×35 basis

The frozen basis is NOT a new quaternion-interpolation grid. Reuse QCL-A5-BASIS-35-v1: 35 of 60 icosahedral rotations with its exact two-copy rank certificate over Q(sqrt(5)), frozen selection SHA 87b029c74932768dc4fdaff8a8ceaf6f63e9da42bac8d32691b35572a9d6cd60.

For fixed 0<=eta,lambda<1, the linear span of J(N_eta(U)) tensor J(N_eta(U)) is spanned by those 35 rotations (existing exact certificate). A four-slot comb is linear in each doubled channel tensor. The switch target is bilinear in single-copy channel Chois JA and JB, independently of Kraus representation. For trace-preserving qubit Choi Tr(J)=2, the linear map (id tensor Tr)(J tensor J)/2 = J recovers a single copy from the doubled tensor. Consequently the switch target is also linear in each doubled tensor. Thus exact equality at all frozen 35x35 pairs is equivalent to exact equality for the continuous two-channel family, conditional on the exact basis certificate and on enforcing all 1225 equations.

The implementation constructs the explicit bilinear Choi contraction, tested against independently implemented Kraus switch for noiseless, noisy and depolarizing channels. exact_basis_gate checks the frozen manifest, SHA, and existing modular-minor evidence. With --recompute-exact it calls the preexisting Q(sqrt(5)) exact 35x35 inverse and 35x60 reconstruction. Without it a result records a dependency on existing evidence, NOT a new independent proof.

Run: OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_universal_switch_basis.py -q
Then: OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_universal_basis_gate.py
Optional costly proof: python scripts/run_qcs01_universal_basis_gate.py --recompute-exact

This supports universal EXACT feasibility, not finite-grid approximate minimax. Diagonal SU2 twirling must be applied only after universal equality and covariance conditions have been established. QCS-01 UNKNOWN.
