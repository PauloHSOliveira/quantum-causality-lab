"""S4.20: six independent reduced-FO exact switch feasibility specifications.

These are complete MATHEMATICAL per-order conditions (PSD + causal +
35x35 output equality), exposed as lazy affine oracles, not assembled
CVXPY SDPs or solved feasibility instances. The six orders form a UNION.
A failed physical candidate is NEVER a proof of infeasibility.
"""
from __future__ import annotations
from .qcs01_fo4_preflight import ORDER_TYPES,physical_slots
from .qcs01_su2_reduced import inventory
from .qcs01_su2_fo4_causal import causal_residuals
from .qcs01_fo4_pair_operator import make_pair_operator,equality_inventory
from .qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA

SCHEMA='QCL-S4-20-SIX-ORDER-FO4-EQUALITY-ORACLE-1'


def six_order_problem_specification(*, eta=None, lam=None):
    """Fail-closed six-member union, one PSD/causal/equality system per order.

    Noise may be unbound (symbolic); binding requires eta,lam both fixed.
    Never confuse the union FO with MIX convex hull or QC-CC.
    """
    if (eta is None)!=(lam is None):
        raise ValueError('Both fixed channel noises must be specified together')
    if eta is not None and (not isinstance(eta,(int,float)) or isinstance(eta,bool) or
                            not isinstance(lam,(int,float)) or isinstance(lam,bool) or
                            not (0<=eta<1 and 0<=lam<1)):
        raise ValueError('Exact basis of rank 35 applies only to 0<=eta,lambda<1')
    s=inventory(4)
    equal=equality_inventory()
    per_order=[]
    for order in ORDER_TYPES:
        per_order.append({'order':order,'physical_slots':list(physical_slots(order)),
            'variable_spin_blocks':[x['psd_block_dim'] for x in s['sectors']],
            'causal_equalities':'A_red(W)=b from S4.13 (5 stages)',
            'basis_pair_equalities':'L_order(W;NA,NA,NB,NB)=SW(NA,NB) for all frozen 35x35 pairs',
            'full_grid_pairs':1225,'grid_equalities_instantiated':0,
            'solver_executed':False,'feasibility':'UNKNOWN'})
    return {'schema_version':SCHEMA,'scope':'EXACT_QCS01_FO4_SIX_INDEPENDENT_ORDER_SPECS_NO_FEASIBILITY_SOLVE',
            'basis_selection_sha256':EXPECTED_SELECTION_SHA,
            'noise_eta':None if eta is None else float(eta),
            'noise_lambda':None if lam is None else float(lam),
            'noise_bound':eta is not None,
            'class_FO':'UNION_OF_SIX_INDEPENDENT_FIXED_ORDER_COMB_SETS',
            'class_MIX':'SEPARATE_CONVEX_HULL_NOT_ASSEMBLED',
            'class_QC_CC':'NOT_ASSEMBLED',
            'n_orders':6,'per_order':per_order,
            'terminal_real_hermitian_variables_per_order':s['real_parameters'],
            'terminal_psd_dims':[x['psd_block_dim'] for x in s['sectors']],
            'raw_complex_grid_equalities_per_order':equal['raw_complex_scalar_equalities'],
            'full_grid_materialized':False,
            'sdp_constructed':False,'solver_executed':False,
            'fo_feasibility':'UNKNOWN','mix_feasibility':'UNKNOWN',
            'qc_cc_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}


def probe_single_pair_all_orders(blocks,a,b,eta,lam,tol=1e-5):
    """Evaluate ONE known feasible candidate for each order, never solve FO.

    Reporting positive distance from the switch for this chosen witness
    does NOT prove infeasibility of any FO order.
    """
    spec=six_order_problem_specification(eta=eta,lam=lam)
    causal=causal_residuals(blocks,n_slots=4,tol=tol)
    if not causal['valid_numeric']:
        raise ValueError('Probe requires a numerically valid FO candidate')
    rows=[]
    reduced={j//2:x for j,x in blocks.items()}
    for order in ORDER_TYPES:
        op=make_pair_operator(order,a,b,eta,lam)
        # Core link uses spin indices 0..5, whereas causal uses doubled keys 0,2,..10.
        item=op.residual_metrics(reduced)
        rows.append({'order':order,**{k:v for k,v in item.items() if k!='order'},
                     'sample_pairs_checked':1,'exact_basis_pairs_remaining':1224,
                     'candidate_not_matching_target_is_not_infeasibility':True,
                     'fo_feasibility':'UNKNOWN'})
    return {'schema_version':SCHEMA,'scope':'ONE_FEASIBLE_CANDIDATE_ONE_PAIR_SIX_ORDERS_DIAGNOSTIC_ONLY',
            'noise_eta':float(eta),'noise_lambda':float(lam),
            'causal_witness_valid_numeric':True,
            'causal_max_residual':causal['max_causal_block_frobenius_residual'],
            'per_order':rows,'solver_executed':False,
            'qcs01_status':'UNKNOWN'}
