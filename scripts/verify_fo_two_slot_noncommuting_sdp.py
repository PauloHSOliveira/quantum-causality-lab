#!/usr/bin/env python3
"""Independently reconstruct causal, PSD, duality and Helstrom checks without solver."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_noncommuting_sdp import verify_serialized

SOURCES=('src/qclab/fo_two_slot_noncommuting_sdp.py',
         'scripts/run_fo_two_slot_noncommuting_sdp.py',
         'scripts/verify_fo_two_slot_noncommuting_sdp.py')

def verify(path):
    report=json.loads(Path(path).read_text())
    if set(report.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Source SHA-256 manifest missing / altered')
    for file in SOURCES:
        if hashlib.sha256((ROOT/file).read_bytes()).hexdigest()!=report['source_sha256'][file]:
            raise ValueError('Source SHA-256 mismatch: '+file)
    return verify_serialized(report)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('report',nargs='?',default=str(ROOT/'evidence/fo-two-slot-noncommuting-clarabel-local.json'))
    args=ap.parse_args()
    print(json.dumps(verify(args.report),indent=2))
