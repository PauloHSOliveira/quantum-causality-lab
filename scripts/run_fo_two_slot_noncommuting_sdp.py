#!/usr/bin/env python3
"""Run full-Hermitian two-slot causal comb SDP for noncommuting replacement boxes."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_noncommuting_sdp import run_sdp,verify_serialized

SOURCES=('src/qclab/fo_two_slot_noncommuting_sdp.py',
         'scripts/run_fo_two_slot_noncommuting_sdp.py',
         'scripts/verify_fo_two_slot_noncommuting_sdp.py')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    ap.add_argument('--dry-run',action='store_true')
    ap.add_argument('--output',default=str(ROOT/'evidence/fo-two-slot-noncommuting-clarabel-local.json'))
    args=ap.parse_args()
    result=run_sdp(solver=args.solver,dry_run=args.dry_run)
    result['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    assert verify_serialized(result).get('valid_numeric',args.dry_run)
    output=Path(args.output)
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(output),'scientific_status':result['scientific_status'],
                      'solver':result['solver'],'verification':result.get('verification'),
                      'analytic_reference':result['analytic_reference']['reference']},indent=2))
