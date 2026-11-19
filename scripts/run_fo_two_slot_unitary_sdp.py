#!/usr/bin/env python3
"""Run non-replacement unitary binary discrimination over a two-slot causal comb."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_unitary_sdp import run_sdp,verify_serialized

SOURCES=('src/qclab/fo_two_slot_unitary_sdp.py',
         'scripts/run_fo_two_slot_unitary_sdp.py',
         'scripts/verify_fo_two_slot_unitary_sdp.py')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    p.add_argument('--dry-run',action='store_true')
    p.add_argument('--output',default='evidence/fo-two-slot-unitary-clarabel-local.json')
    args=p.parse_args()
    report=run_sdp(solver=args.solver,dry_run=args.dry_run)
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in SOURCES}
    assert verify_serialized(report).get('valid_numeric',args.dry_run)
    target=Path(args.output)
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(target), 'scope':report['scope'],
                      'scientific_status':report['scientific_status'],
                      'solver':report['solver'],
                      'verification':report.get('verification'),
                      'analytic_reference':report['analytic_calibration']['reference']},indent=2))
