#!/usr/bin/env python3
"""Run sequential AND parallel unrestricted quantum SDP for provable noisy gap."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_noisy_separation import run_sdp,verify_serialized
SOURCES=('src/qclab/fo_two_slot_noisy_separation.py',
         'scripts/run_fo_two_slot_noisy_separation.py',
         'scripts/verify_fo_two_slot_noisy_separation.py')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    parser.add_argument('--dry-run',action='store_true')
    parser.add_argument('--output',default='evidence/fo-two-slot-noisy-separation-clarabel-local.json')
    args=parser.parse_args()
    result=run_sdp(solver=args.solver,dry_run=args.dry_run)
    result['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in SOURCES}
    assert verify_serialized(result).get('valid_numeric',args.dry_run)
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'scope':result['scope'],
        'scientific_status':result['scientific_status'],'solver':result['solver'],
        'exact_separation':{k:result['analytic_certificate'][k] for k in (
            'classical_gap','robust_separation_lower','physical_separation_lower')},
        'verification':result.get('verification')},indent=2))
