#!/usr/bin/env python3
"""Optional CVXPY+Clarabel ONE SLOT calibration: unrestricted vs SU2 reduction."""
import argparse,hashlib,json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_reduced_sdp import run,verify_serialized
from run_qcs01_su2_reduced import SOURCES


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--solver',default='CLARABEL',choices=('CLARABEL','SCS'))
    p.add_argument('--dry-run',action='store_true')
    p.add_argument('--output',default='evidence/qcs01-su2-fo1-conic-clarabel-local.json')
    args=p.parse_args()
    report=run(solver=args.solver,dry_run=args.dry_run)
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    assert verify_serialized(report).get('valid_numeric',args.dry_run)
    dest=Path(args.output);dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(dest),'status':report['status'],
      'solver_metrics':report['solver_metrics'],'verification':report.get('verification'),
      'qcs01_status':'UNKNOWN'},indent=2))

if __name__=='__main__':main()
