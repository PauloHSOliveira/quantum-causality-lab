# Sprint 4.20 — Six FO feasibility systems: full mathematical specification, solver pending

For each of the six orders AABB, ABAB, ABBA, BAAB, BABA, BBAA, separately find six Schur PSD variables X_j with dimensions [168,360,300,140,36,4] subject to:

1. PSD X_j >= 0 for each sector;
2. The five-stage reduced FO causal equations A_red(X)=b from Sprints 4.13–4.14;
3. 1,225 independent EXACT 16×16 Choi equalities L_order(X; JA(i),JA(i),JB(k),JB(k)) = J_switch(i,k) on the frozen 35×35 basis.

Here eta,lambda are fixed and each is <1 for the exact-basis rank argument. FO is the UNION of the six order-specific feasibility sets, not a convex relaxation. MIX and QC-CC are separate problems and are not assembled by this sprint.

The Python API exposes a lazy single-pair affine forward/adjoint operator and six separate problem inventories. Its optional one-pair probe evaluates one physical FO witness for each order and reports residuals WITHOUT making any infeasibility inference. Neither a joint 1,225-pair CVXPY formulation nor a feasibility solver/certificate is implemented. The full system remains computationally challenging: six PSD sectors with 268,736 terminal real variables per order before equalities, and up to 313,600 raw complex equalities per order.

Run: OPENBLAS_NUM_THREADS=1 python -m pytest tests/test_qcs01_fo4_six_orders.py -q
Then: OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_six_orders.py
Example one-pair (NOT official QCS noise): OPENBLAS_NUM_THREADS=1 python scripts/run_qcs01_fo4_six_orders.py --eta 0.125 --lam 0.25 --probe-one-pair

Research gate: until complete per-order feasibility problems are actually solved and independently certified, all six remain UNKNOWN. Nothing here establishes FO, MIX, or QC-CC feasibility/infeasibility for the switch. Next engineering task: resource-bounded matrix-free/conic solution strategy for 1225 pair equalities and independent primal/dual evidence.
