"""Exact symbolic FO comb-size inventory and fail-closed execution gate.

Counts refer to an explicit 5-cone (four prefixes + terminal) *proposed*
fixed-order comb formulation; NOT to a CVXPY canonicalized solver problem.
"""
from __future__ import annotations
from .fo_comb import causal_hilbert_factors,comb_prefix_dimensions,causal_equality_counts


def fo_capacity_inventory(n_slots=4, *,d_p=4,d_slot=2,d_f=4,n_test_pairs=0):
    if n_test_pairs<0: raise ValueError('Negative number of test pairs')
    factors=causal_hilbert_factors(n_slots,d_p=d_p,d_slot=d_slot,d_f=d_f)
    block_dims=comb_prefix_dimensions(n_slots,d_p=d_p,d_slot=d_slot,d_f=d_f)
    causal_eqs=causal_equality_counts(n_slots,d_p=d_p,d_slot=d_slot,d_f=d_f)
    # Complex Hermitian d×d has d² independent real parameters.
    n_variables=sum(d*d for d in block_dims)
    # Each matrix equality of complex Hermitian size m×m imposes m² real
    # equations. Raw counting; some may be linearly dependent.
    ext_choi_dim=d_p*d_f
    objective_eq=n_test_pairs*(ext_choi_dim**2)
    dense_storage=sum(d*d*16 for d in block_dims)
    return {
        'schema_version':'QCL-S4-FO-CAPACITY-1',
        'class':'FO_ONE_FIXED_ORDER',
        'n_slots':n_slots,
        'hilbert_factors':[{'label':x,'dimension':d} for x,d in factors],
        'psd_block_shapes':[[d,d] for d in block_dims],
        'n_psd_blocks':len(block_dims),
        'n_real_scalar_variables':n_variables,
        'n_equalities':sum(causal_eqs)+objective_eq,
        'n_causal_equalities_raw':sum(causal_eqs),
        'n_test_equalities_raw':objective_eq,
        'causal_equality_counts':list(causal_eqs),
        'n_test_pairs':n_test_pairs,
        'dense_complex128_storage_bytes':dense_storage,
        'estimated_canonicalization_ram':None,
        'expected_solver_ram':None,
        'unit':'bytes',
        'canonicalization_observed':False,
        'solver_observed':False,
        'counting_notes':'Real degrees of Hermitian cone variables; raw real scalar matrix-equality entries, not row rank or solver canonicalization. Fixed-order comb constraints only; finite comparison of switch channels is not yet an instantiated SDP.',
    }


def capacity_gate(inventory:dict, *,ram_budget_bytes:int, max_real_variables=1_000_000,
                  require_validated_solver_estimate=True):
    """Fail closed unless complete, budgeted and measured memory information exists."""
    if not isinstance(ram_budget_bytes,int) or ram_budget_bytes<=0:
        raise ValueError('Budget must be a positive integer of bytes')
    if not isinstance(max_real_variables,int) or max_real_variables<=0:
        raise ValueError('Variable cap must be a positive integer')
    if inventory.get('schema_version')!='QCL-S4-FO-CAPACITY-1':
        raise ValueError('Unrecognized inventory')
    reasons=[]
    if inventory['n_real_scalar_variables']>max_real_variables:
        reasons.append('REAL_VARIABLE_CAP_EXCEEDED')
    if inventory['dense_complex128_storage_bytes']>ram_budget_bytes:
        reasons.append('DENSE_PSD_STORAGE_EXCEEDS_RAM_BUDGET')
    if require_validated_solver_estimate:
        for key in ('estimated_canonicalization_ram','expected_solver_ram'):
            if inventory.get(key) is None:
                reasons.append(key.upper()+'_UNMEASURED')
            elif inventory[key]>ram_budget_bytes:
                reasons.append(key.upper()+'_EXCEEDS_RAM_BUDGET')
    return {'allowed':not reasons,'decision':'ALLOW' if not reasons else 'BLOCKED',
            'reasons':reasons,'ram_budget_bytes':ram_budget_bytes,
            'max_real_variables':max_real_variables}
