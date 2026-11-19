#!/usr/bin/env python3
"""Audit serialized HiGHS witnesses exactly without calling a solver."""
from __future__ import annotations
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
from qclab.fo_reduced_lp import (
    verify_serialized_diagonal_comb_certificate,deterministic_policy_benchmark,
    build_diagonal_comb_lp,primal_to_labeled_operators)
from qclab.fo_validation import validate_fo_primal_witness
ROOT=Path(__file__).resolve().parents[1]


def verify(path:Path)->dict:
    doc=json.loads(Path(path).read_text())
    if (doc.get('schema_version')!='QCL-S4-FO-REDUCED-PILOT-1' or
        doc.get('scope')!='DIAGONAL_PSD_CLASSICAL_FO; NOT_GENERAL_QUANTUM_SDP; NOT_QUANTUM_SWITCH; NOT_QCS01' or
        doc.get('full_fo_4slot_status')!='BLOCKED_CAPACITY_GATE; no extrapolation from diagonal LP'):
        raise ValueError('Pilot has wrong scientific scope')
    for name,digest in doc['source_sha256'].items():
        if not name.startswith(('src/qclab/','scripts/')) or hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('Source hash differs: '+name)
    if len(doc['models'])!=2:raise ValueError('Expected both 1- and 2-slot pilots')
    expected={1:'3/4',2:'15/16'}
    for sol in doc['models']:
        n=sol['slots']
        if n not in expected or sol.get('fixed_second_input') is not None:raise ValueError('Unexpected model')
        check=verify_serialized_diagonal_comb_certificate(sol)
        enumeration=deterministic_policy_benchmark(n)
        if check['exact_optimum']!=expected[n] or enumeration!=sol.get('independent_policy_enumeration'):
            raise ValueError('Exact solver/enumeration mismatch')
        levels,terminal=primal_to_labeled_operators(build_diagonal_comb_lp(n),sol['primal'])
        check_embedding=validate_fo_primal_witness(levels,terminal)
        if not check_embedding['valid_numeric'] or check_embedding['max_causal_residual']>1e-12:
            raise ValueError('Diagonal solution violates FO numeric embedding')
        # The PSD of diagonal matrices is established EXACTLY by the rational x >= 0 test above.
    cases=doc['fixed_second_input_solver_certificates']
    if len(cases)!=2 or {v['fixed_second_input'] for v in cases}!={0,1}:
        raise ValueError('Expected both fixed-second-input cases')
    for sol in cases:
        if verify_serialized_diagonal_comb_certificate(sol)['exact_optimum']!='7/8':
            raise ValueError('Fixed policy optimum should be 7/8')
    benchmark=deterministic_policy_benchmark(2,fixed_second_input=True)
    if benchmark!=doc['fixed_second_input_benchmark'] or benchmark['exact_optimum']!='7/8':
        raise ValueError('Fixed policy enumeration mismatch')
    return {'valid_exact':True,'one_slot_optimum':'3/4','two_slot_adaptive_optimum':'15/16',
            'two_slot_fixed_input_optimum':'7/8','adaptation_advantage':'1/16',
            'solver_calls_by_verifier':0,
            'scientific_scope':'Classical diagonal PSD FO restriction; no quantum-switch result'}


if __name__=='__main__':
    path=ROOT/'evidence/fo-reduced-lp-pilot.json'
    print(json.dumps(verify(path),indent=2))
