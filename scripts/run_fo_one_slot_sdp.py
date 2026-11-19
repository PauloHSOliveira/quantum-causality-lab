#!/usr/bin/env python3
"""Run a genuine one-slot quantum comb conic SDP; save witnesses and resource metrics."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_one_slot_sdp import run_one_slot_comb,verify_serialized

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    p.add_argument('--output',default=str(ROOT/'evidence/fo-one-slot-clarabel-local.json'))
    args=p.parse_args()
    result=run_one_slot_comb(solver=args.solver)
    files=('src/qclab/fo_one_slot_sdp.py','src/qclab/certification.py','src/qclab/quantum_tester_sdp.py',
           'scripts/run_fo_one_slot_sdp.py','scripts/verify_fo_one_slot_sdp.py')
    result['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in files}
    assert verify_serialized(result)['valid_numeric']
    output=Path(args.output);output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(output),'scope':result['scope'],
                      'verification':result['verification'],'solver':result['solver']},indent=2))
