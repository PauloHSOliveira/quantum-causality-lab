# Sprint 4.17 — Physical FO4/switch link

This sprint implements four-slot physical-channel insertion for one fixed order, using the existing SU(2)-reduced forward kernel. A and B are independently specified noisy unitary channels, each inserted twice in four distinct physical slots; the target coherent switch calls each channel once and retains both control and target. Six type orderings are supported. Input/output Choi convention: QCL-MATH-001/v0.2.1.

The rotation_to_su2 adapter lifts the existing frozen SO(3) rotation representation, up to irrelevant global sign. Its adjoint convention is tested on Pauli operators.

Run: OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_switch_fo4.py -q
Then: OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_switch_fo4.py

A candidate FO process is compared with the physical Kraus-switch Choi. A nonzero mismatch for one candidate proves only that this candidate fails, not that all FO processes fail. No optimization, QCS-01 feasibility, MIX, or QC-CC is solved. QCS-01 UNKNOWN.
