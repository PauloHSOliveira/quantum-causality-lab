#!/usr/bin/env python3
"""Independent, solver-free verification of a two-slot causal comb SDP report."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_sdp import verify_serialized


def verify(path):
    doc=json.loads(Path(path).read_text())
    expected={'src/qclab/fo_two_slot_sdp.py','scripts/run_fo_two_slot_sdp.py',
              'scripts/verify_fo_two_slot_sdp.py'}
    if set(doc.get('source_sha256',{}))!=expected:
        raise ValueError('Missing or extra source hash entries')
    for name,sha in doc['source_sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=sha:
            raise ValueError('Source SHA-256 mismatch: '+name)
    return verify_serialized(doc)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('report',nargs='?',default=str(ROOT/'evidence/fo-two-slot-clarabel-local.json'))
    args=parser.parse_args()
    print(json.dumps(verify(args.report),indent=2))
