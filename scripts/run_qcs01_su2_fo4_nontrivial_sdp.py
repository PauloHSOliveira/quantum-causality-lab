#!/usr/bin/env python3
"""Small nonconstant CVXPY conic calibration; FO4 capacity only, no solve."""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_nontrivial_sdp import run_small_conic

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n-slots',type=int,choices=(1,2,4),default=2)
    p.add_argument('--solver',default='CLARABEL');p.add_argument('--dry-run',action='store_true')
    p.add_argument('--output',default='evidence/qcs01-su2-fo2-nontrivial-conic-local.json')
    a=p.parse_args()
    report=run_small_conic(n_slots=a.n_slots,solver=a.solver,dry_run=a.dry_run)
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    metrics=report.get('solver_metrics')
    print(json.dumps({'report':str(path),'status':report['status'],
                      'n_slots':a.n_slots,'solver_metrics':metrics,
                      'verification':report.get('verification'),
                      'solver_executed':report['solver_executed'],
                      'qcs01_status':'UNKNOWN'},indent=2,allow_nan=False))
