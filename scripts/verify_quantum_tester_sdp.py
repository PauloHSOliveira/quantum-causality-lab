#!/usr/bin/env python3
"""Independent reconstruction of serialized quantum PSD witnesses. NO SOLVER."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.quantum_tester_sdp import verify_exact_serialized,verify_numeric_serialized


def verify(path):
    doc=json.loads(Path(path).read_text())
    if doc.get('schema_version')!='QCL-S4-QUANTUM-TESTER-REPORT-1' or doc.get('scope')!='RESTRICTED_FIXED_ORDER_TESTER; NOT_FULL_FO_4SLOTS; NOT_QCS01':
        raise ValueError('Incorrect report scope/schema')
    for name,digest in doc['source_sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('Source digest mismatch: '+name)
    exact=verify_exact_serialized(doc['exact_one_slot'])
    if len(doc['runs'])!=2 or [r['slots'] for r in doc['runs']]!=[1,2]:
        raise ValueError('Expected one- and two-slot witnesses')
    numeric=[verify_numeric_serialized(r) for r in doc['runs']]
    if bool(doc['conic_sdp_solver_executed'])!=all(r['solver']['is_actual_conic_sdp_solver'] for r in doc['runs']):
        raise ValueError('Backend/conic status discrepancy')
    return {'schema':'QCL-S4-QUANTUM-TESTER-REPORT-1','exact':exact,
            'numerical':numeric,'verifier_solver_calls':0,
            'scope':'quantum PSD measurement tester only; NOT four-slot QCS-01',
            'evidence':'EXACT_1SLOT_PLUS_UNVERIFIED_NUMERIC_1_2SLOT'}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('file',nargs='?',default=str(ROOT/'evidence/fo-quantum-povm-pilot.json'))
    args=parser.parse_args()
    print(json.dumps(verify(args.file),indent=2))
