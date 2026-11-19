#!/usr/bin/env python3
"""Two-slot Hermitian causal-comb SDP: capacity check or actual CVXPY solve."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_sdp import run_two_slot, verify_serialized

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    parser.add_argument('--dry-run',action='store_true',help='Canonicalize without invoking solver')
    parser.add_argument('--output',default=str(ROOT/'evidence/fo-two-slot-clarabel-local.json'))
    args=parser.parse_args()
    result=run_two_slot(solver=args.solver,dry_run=args.dry_run)
    files=('src/qclab/fo_two_slot_sdp.py','scripts/run_fo_two_slot_sdp.py',
           'scripts/verify_fo_two_slot_sdp.py')
    result['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                             for name in files}
    assert verify_serialized(result).get('valid_numeric',args.dry_run)
    path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'scope':result['scope'],
                      'scientific_status':result['scientific_status'],
                      'solver':result['solver'],
                      'verification':result.get('verification')},indent=2))
