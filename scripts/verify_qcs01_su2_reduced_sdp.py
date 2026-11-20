#!/usr/bin/env python3
"""Solver-free re-check of one-slot reduced/full primal witnesses and source SHA."""
import argparse,hashlib,json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_reduced_sdp import verify_serialized
from run_qcs01_su2_reduced import SOURCES


def verify(path):
    doc=json.loads(Path(path).read_text())
    if set(doc.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Missing SHA256 sources')
    for name in SOURCES:
        if doc['source_sha256'][name]!=hashlib.sha256((ROOT/name).read_bytes()).hexdigest():
            raise ValueError('Source SHA256 mismatch '+name)
    return verify_serialized(doc)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report',nargs='?',default='evidence/qcs01-su2-fo1-conic-clarabel-local.json')
    print(json.dumps(verify(p.parse_args().report),indent=2))
