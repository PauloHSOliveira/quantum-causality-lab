#!/usr/bin/env python3
"""Regenerate/verify a Sprint-4 partial audit without a solver or MATLAB."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
from qclab.fo_capacity import fo_capacity_inventory,capacity_gate
from qclab.fo_comb import fo_type_orders,verify_memoryless_causal_chain
from qclab.fo_problem import four_slot_switch_samples
from qclab.channels import unitary,I2,H,X
from qclab.baseline_compat import UPSTREAM_COMMIT,UPSTREAM_BLOB

ROOT=Path(__file__).resolve().parents[1]


def verify(data):
    if data.get('schema_version')!='QCL-S4-PILOT-1' or 'NOT_SOLVED_SDP' not in data.get('scope',''):
        raise AssertionError('Invalid audit scope')
    for key,expected in data['source_sha256'].items():
        actual=hashlib.sha256((ROOT/key).read_bytes()).hexdigest()
        if expected!=actual:raise AssertionError('Source hash mismatch: '+key)
    if (data['baseline_source']['commit']!=UPSTREAM_COMMIT or
        data['baseline_source']['blob']!=UPSTREAM_BLOB):
        raise AssertionError('Baseline reference changed')
    cap=data['fo_four_slot_abab']['capacity']
    if cap!=fo_capacity_inventory(4,n_test_pairs=4):
        raise AssertionError('FO capacity inventory does not match independent calculation')
    if data['fo_four_slot_abab']['full_1225_pair_inventory'] != fo_capacity_inventory(4,n_test_pairs=1225):
        raise AssertionError('Full FO inventory mismatch')
    if data['fo_four_slot_abab']['gate_8_gib'] != capacity_gate(cap,ram_budget_bytes=8*1024**3):
        raise AssertionError('Capacity gate mismatch')
    if data['fo_four_slot_abab']['gate_8_gib']['allowed']:
        raise AssertionError('Unsafe premature SDP run')
    if data['fo_four_slot_abab']['physical_slot_order']!=['A1','B1','A2','B2']:
        raise AssertionError('Wrong slot order')
    if data['fo_four_slot_abab']['exact_finite_basis_sha256'] != json.loads(
        (ROOT/'evidence/basis-35-manifest.json').read_text())['selection_sha256']:
        raise AssertionError('Wrong basis identity')
    observed=four_slot_switch_samples([0,1],[1,2])
    declared=data['fo_four_slot_abab']['test_pairs']
    if len(declared)!=len(observed):raise AssertionError('Wrong test pair count')
    for expected,actual in zip(declared,observed):
        for k in ['A_icosahedral_index','B_icosahedral_index','target_chosen',
                  'candidate_chosen','error_certified','comparison_not_an_sdp']:
            if expected[k]!=actual[k]: raise AssertionError('Wrong target or candidate semantics')
        if abs(expected['frobenius_gap_diagnostic']-actual['frobenius_gap_diagnostic'])>1e-10:
            raise AssertionError('Incorrect diagnostic value')
        if expected['half_diamond_error'] is not None:
            raise AssertionError('Diamond distance was not certified')
    if data['solver']['status']!='NOT_RUN' or data['qcs01_viability']!='UNKNOWN':
        raise AssertionError('Unjustified scientific conclusion')
    if data['baseline_source']['original_matlab_execution']['original_upstream_executed']:
        raise AssertionError('Cannot claim original source executed in this audit')
    return {'verified':True,'scope':'FO_ABAB_PARTIAL_PILOT_ONLY',
            'causal_equations':cap['n_causal_equalities_raw'],
            'test_pairs':len(declared),'actual_fo_sdp_solved':False}

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('audit',nargs='?',default=str(ROOT/'evidence/sprint4-pilot-audit.json'))
    args=ap.parse_args()
    try:print(json.dumps(verify(json.loads(Path(args.audit).read_text())),indent=2))
    except (ValueError,AssertionError,KeyError) as e:ap.exit(1,'SPRINT 4 AUDIT INVALID: '+str(e)+'\n')
