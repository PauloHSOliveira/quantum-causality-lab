#!/usr/bin/env python3
"""No-solver verification of independent 1/2-slot conic/FO4 sparse preflight."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_sparse_sdp import verify_result
from run_qcs01_su2_fo4_causal import SOURCES


def verify(filename):
    report=json.loads(Path(filename).read_text())
    if set(report.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Missing SHA256 source manifest')
    for filename in SOURCES:
        if hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()!=report['source_sha256'][filename]:
            raise ValueError('Source SHA256 changed: '+filename)
    return verify_result(report)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/qcs01-su2-fo2-conic-local.json')
    a=p.parse_args()
    print(json.dumps(verify(a.report),indent=2))
