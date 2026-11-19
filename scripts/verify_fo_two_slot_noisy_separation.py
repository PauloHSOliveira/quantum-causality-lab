#!/usr/bin/env python3
"""Solver-free hash-checked independent noisy sequential-vs-parallel certificate audit."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.fo_two_slot_noisy_separation import verify_serialized
SOURCES=('src/qclab/fo_two_slot_noisy_separation.py',
         'scripts/run_fo_two_slot_noisy_separation.py',
         'scripts/verify_fo_two_slot_noisy_separation.py')


def verify(path):
    data=json.loads(Path(path).read_text())
    if set(data.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Missing or extra source SHA-256 entries')
    for file in SOURCES:
        if hashlib.sha256((ROOT/file).read_bytes()).hexdigest()!=data['source_sha256'][file]:
            raise ValueError('Source SHA-256 mismatch: '+file)
    return verify_serialized(data)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('report',nargs='?',default='evidence/fo-two-slot-noisy-separation-clarabel-local.json')
    args=parser.parse_args()
    print(json.dumps(verify(args.report),indent=2))
