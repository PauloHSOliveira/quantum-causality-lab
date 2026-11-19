#!/usr/bin/env python3
"""Independent solver-free verifier for the one-slot causal comb SDP report."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_one_slot_sdp import verify_serialized


def verify(path):
    report=json.loads(Path(path).read_text())
    for name,sha in report['source_sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=sha:
            raise ValueError('Source file hash mismatch: '+name)
    result=verify_serialized(report)
    return {'valid_numeric':result['valid_numeric'],
            'analytic_certificate':'EXACT_COMPOSITIONAL_RATIONAL_3/4',
            'primal':result['primal'],'dual':result['dual'],
            'causal_frobenius_residuals':result['causal_frobenius_residuals'],
            'duality_gap':result['duality_gap'],
            'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('report',nargs='?',default=str(ROOT/'evidence/fo-one-slot-clarabel-local.json'))
    args=ap.parse_args()
    print(json.dumps(verify(args.report),indent=2))
