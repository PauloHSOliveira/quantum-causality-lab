#!/usr/bin/env python3
"""Independent-process conic calibration for 1/2 CT slots; FO4 gate stays closed."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_sparse_sdp import run_calibration,verify_result
from run_qcs01_su2_fo4_causal import SOURCES


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n-slots',type=int,choices=(1,2,4),default=2)
    p.add_argument('--solver',choices=('CLARABEL','SCS'),default='CLARABEL')
    p.add_argument('--dry-run',action='store_true')
    p.add_argument('--output',default='evidence/qcs01-su2-fo2-conic-local.json')
    args=p.parse_args()
    report=run_calibration(n_slots=args.n_slots,solver=args.solver,dry_run=args.dry_run)
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    audit=verify_result(report)
    dst=Path(args.output);dst.parent.mkdir(parents=True,exist_ok=True)
    dst.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(dst),'status':report['status'],
                      'solver_metrics':report.get('solver_metrics'),
                      'verification':report.get('verification'),
                      'sparse_inventory':report.get('sparse'),
                      'audit':audit,'qcs01_status':'UNKNOWN'},indent=2))

if __name__=='__main__':main()
