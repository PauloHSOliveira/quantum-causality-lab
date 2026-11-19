"""Fail-closed symbolic QCS-01 four-slot FO audit; no dense comb allocation.

QCL-MATH-001/v0.2.1: P=(control,target)_in dimension 4,
F=(control,target)_out dimension 4, four independent qubit slots. The
physical slots are labelled A1/A2/B1/B2; repeated-channel Choi matrices
are identified only during insertion. An FO type order represents ONE member
of a six-element *union*, not a simultaneous mixed-order optimisation.
"""
from __future__ import annotations

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

SCHEMA = 'QCL-S4-FO4-PREFLIGHT-1'
SCOPE = 'QCS01_FOUR_SLOT_FIXED_ORDER_SIX_TYPE_ORDERS_SYMBOLIC_CAPACITY_ONLY; NOT_SOLVED_SDP'
CONVENTIONS_ID = 'QCL-MATH-001/v0.2.1'
BASIS_ID = 'QCL-A5-BASIS-35-v1'
FROZEN_SELECTION_SHA256 = '87b029c74932768dc4fdaff8a8ceaf6f63e9da42bac8d32691b35572a9d6cd60'
FROZEN_ROTATION_ORDER_SHA256 = '46e15f6c6d3b8711cd42cd1179ef7b6b6825998c7561099d9f95b37751c941ad'
FROZEN_INDICES = (0,1,3,6,8,9,13,15,16,19,20,21,23,26,27,28,29,30,31,32,33,38,40,41,42,44,45,46,48,51,52,53,57,58,59)
ORDERS = tuple(''.join(xs) for xs in sorted(set(permutations('AABB'))))
ORDER_TYPES = ('AABB','ABAB','ABBA','BAAB','BABA','BBAA')
MAX_DENSE_VARIABLES = 1_000_000
DEFAULT_RAM_BUDGET_BYTES = 8*1024**3


def physical_slots(types: str) -> tuple[dict, ...]:
    """Physical order map; A1/A2 are never collapsed into one physical slot."""
    if types not in ORDER_TYPES:
        raise ValueError('Invalid four-slot order; require two A and two B')
    counts={'A':0,'B':0}
    slots=[]
    for k,kind in enumerate(types,1):
        counts[kind]+=1
        unique=f'{kind}{counts[kind]}'
        slots.append({'position':k,'type':kind,'physical_label':unique,
                      'input_axis':f'I{k}','output_axis':f'O{k}',
                      'box_choi_binding':kind})
    if set(s['physical_label'] for s in slots)!={'A1','A2','B1','B2'}:
        raise AssertionError('Slot labels not unique')
    return tuple(slots)


def symbolic_capacity(*, n_test_pairs=1225, d_p=4, d_slot=2, d_f=4) -> dict:
    """Count Hermitian DOFs and raw equality entries, NOT CVXPY cone shape.

    This mirrors the fixed-order formulas in fo_capacity.py but is computed
    independently here; cross-check against that module in repo tests.
    """
    for name,value in {'n_test_pairs':n_test_pairs,'d_p':d_p,'d_slot':d_slot,'d_f':d_f}.items():
        if not isinstance(value,int) or isinstance(value,bool) or value<0 or (name!='n_test_pairs' and value==0):
            raise ValueError(f'Invalid dimension/count: {name}')
    levels=[d_p*d_slot**(2*k-1) for k in range(1,5)]
    terminal=d_p*d_slot**8*d_f
    levels.append(terminal)
    equalities=[d_p**2]
    equalities.extend((d_p*d_slot**(2*k-2))**2 for k in range(2,5))
    equalities.append((d_p*d_slot**8)**2)
    objective_eq=n_test_pairs*(d_p*d_f)**2
    axes=['P']
    for k in range(1,5):axes.extend((f'I{k}',f'O{k}'))
    axes+=['F']
    return {'hilbert_axes':axes,'hilbert_dimensions':[d_p]+[d_slot]*8+[d_f],
            'psd_block_shapes':[[d,d] for d in levels],
            'n_psd_blocks':len(levels),
            'n_real_scalar_variables':sum(d*d for d in levels),
            'n_causal_equalities_raw':sum(equalities),
            'causal_equality_counts_raw':equalities,
            'n_test_pairs':n_test_pairs,
            'n_test_equalities_raw':objective_eq,
            'n_equalities_raw':sum(equalities)+objective_eq,
            'dense_psd_complex128_bytes':sum(d*d*16 for d in levels),
            'canonicalization_observed':False,'solver_observed':False,
            'estimated_canonicalization_ram':None,'expected_solver_ram':None,
            'counting_notes':'Dimensions of the UNREDUCED CT FO comb; raw Hermitian entry counts are not independent constraint ranks. No objective rows have been instantiated. The 35x35 basis applies to exact equality only.'}


def strict_gate(capacity:dict,*,ram_budget_bytes=DEFAULT_RAM_BUDGET_BYTES,
                max_real_variables=MAX_DENSE_VARIABLES)->dict:
    if type(ram_budget_bytes) is not int or ram_budget_bytes<=0:
        raise ValueError('RAM budget must be positive integer')
    if type(max_real_variables) is not int or max_real_variables<=0:
        raise ValueError('Variable cap must be positive integer')
    reasons=[]
    if capacity['n_real_scalar_variables']>max_real_variables:
        reasons.append('REAL_VARIABLE_CAP_EXCEEDED')
    if capacity['dense_psd_complex128_bytes']>ram_budget_bytes:
        reasons.append('DENSE_PSD_STORAGE_EXCEEDS_RAM_BUDGET')
    if capacity['estimated_canonicalization_ram'] is None:
        reasons.append('CANONICALIZATION_RAM_UNMEASURED')
    elif capacity['estimated_canonicalization_ram']>ram_budget_bytes:
        reasons.append('CANONICALIZATION_RAM_EXCEEDS_BUDGET')
    if capacity['expected_solver_ram'] is None:
        reasons.append('SOLVER_RAM_UNMEASURED')
    elif capacity['expected_solver_ram']>ram_budget_bytes:
        reasons.append('SOLVER_RAM_EXCEEDS_BUDGET')
    return {'allowed':not reasons,'decision':'ALLOW' if not reasons else 'BLOCKED',
            'reasons':reasons,'ram_budget_bytes':ram_budget_bytes,
            'max_real_variables':max_real_variables}


def validated_basis_manifest(path: str | Path) -> dict:
    path=Path(path)
    raw=path.read_bytes()
    doc=json.loads(raw)
    selection=doc.get('rotation_indices_zero_based_ordered')
    if not (doc.get('basis_id')==BASIS_ID and doc.get('rank')==35 and
            doc.get('basis_matrix_shape')==[100,35] and
            doc.get('index_base')==0 and doc.get('field')=='Q(sqrt5)' and
            doc.get('selection_sha256')==FROZEN_SELECTION_SHA256 and
            doc.get('rotation_order_sha256')==FROZEN_ROTATION_ORDER_SHA256 and
            isinstance(selection,list) and len(selection)==35 and
            all(type(v) is int and 0<=v<60 for v in selection) and
            len(set(selection))==35 and tuple(selection)==FROZEN_INDICES):
        raise ValueError('Basis-35 manifest differs from frozen QCS-01 selection')
    return {'basis_id':doc['basis_id'],
            'selection_sha256':doc['selection_sha256'],
            'rotation_order_sha256':doc['rotation_order_sha256'],
            'manifest_file_sha256':sha256(raw).hexdigest(),
            'basis_cardinality_per_box':35,'test_pairs':35**2,
            'selection_indices':selection,
            'exact_rank_proof':'EXISTING_PROJECT_EVIDENCE_NOT_REEXECUTED_IN_PREFLIGHT',
            'scope':'EXACT_EQUALITY_BASIS_ONLY_NOT_APPROXIMATE_DIAMOND_CERTIFICATE'}


def build_preflight(basis_path:str|Path, *,ram_budget_bytes=DEFAULT_RAM_BUDGET_BYTES,
                    max_real_variables=MAX_DENSE_VARIABLES)->dict:
    basis=validated_basis_manifest(basis_path)
    per_order=[]
    for order in ORDER_TYPES:
        inventory=symbolic_capacity(n_test_pairs=basis['test_pairs'])
        gate=strict_gate(inventory,ram_budget_bytes=ram_budget_bytes,
                         max_real_variables=max_real_variables)
        per_order.append({'type_order':order,'physical_slots':physical_slots(order),
                          'hilbert_axes':inventory['hilbert_axes'],
                          'gate':gate})
    inventory=symbolic_capacity(n_test_pairs=basis['test_pairs'])
    return {'schema_version':SCHEMA,'scope':SCOPE,
            'conventions_id':CONVENTIONS_ID,
            'external_systems':{'P':'C.in ⊗ T.in','F':'C.out ⊗ T.out',
                                'input_dimension':4,'output_dimension':4},
            'repeated_box_insertion':{'physical_slots_independent_before_binding':True,
                                      'identify_only_when_linking':['A1=A2','B1=B2'],
                                      'slotwise_multilinear_before_binding':True,
                                      'quadratic_in_each_repeated_box_after_binding':True},
            'basis':basis,'per_order_capacity':inventory,'orders':per_order,
            'fo_class':'UNION_OF_SIX_FIXED_ORDER_COMB_SETS',
            'mix_class':'CONVEX_HULL_REQUIRES_SEPARATE_SUBNORMALIZED_MODEL_NOT_IMPLEMENTED',
            'qc_cc_class':'HISTORY_DEPENDENT_PROCESS_NOT_IMPLEMENTED',
            'target':'COHERENT_QUANTUM_SWITCH_WITH_CONTROL_AND_TARGET_PRESERVED',
            'equality_model':'SPECIFICATION_ONLY_NOT_CONSTRUCTED',
            'finite_basis_equalities':'COUNTS_ONLY_NOT_INSTANTIATED',
            'solver_executed':False,'canonicalization_executed':False,
            'qcs01_status':'UNKNOWN','fo_feasibility':'UNKNOWN',
            'mix_feasibility':'UNKNOWN','qc_cc_feasibility':'UNKNOWN'}


def kron_slot_chois(slot_chois):
    """Small probe only: tensor four independent 4x4 slot Chois (256x256).

    This is NOT a full CT process operator, is not a simulated switch and
    does not allocate the 4096x4096 terminal comb. Arbitrary complex arrays
    are allowed for multilinearity checks, even when not CPTP.
    """
    import numpy as np
    if len(slot_chois)!=4:raise ValueError('Require four independent physical slots')
    pieces=[]
    for v in slot_chois:
        a=np.asarray(v,complex)
        if a.shape!=(4,4) or not np.isfinite(a).all():
            raise ValueError('Every slot requires a finite 4x4 Choi matrix')
        pieces.append(a)
    out=pieces[0]
    for a in pieces[1:]:out=np.kron(out,a)
    return out


def bind_repeated_chois(order:str,a,b):
    """Return ordered per-position Chois only; never equate physical axes."""
    types=physical_slots(order)
    return tuple(a if x['type']=='A' else b for x in types)
