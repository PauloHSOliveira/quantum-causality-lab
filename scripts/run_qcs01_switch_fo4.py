#!/usr/bin/env python3
"""Sprint 4.17: deterministic one-pair FO4 vs switch link audit; no solver."""
import argparse, json, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_covariance import su2
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks
from qclab.qcs01_switch_fo4 import comparison

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--order',choices=('AABB','ABAB','ABBA','BAAB','BABA','BBAA'),default='ABAB')
    p.add_argument('--eta',type=float,default=.125)
    p.add_argument('--lam',type=float,default=.25)
    p.add_argument('--output',default='evidence/s417-switch-link-reference.json')
    a=p.parse_args()
    if not (0<=a.eta<=1 and 0<=a.lam<=1):p.error('Noise outside [0,1]')
    report=comparison(coherent_control_bypass_blocks(4),a.order,
                      su2([1,1,0,0]),su2([1,0,1,0]),a.eta,a.lam)
    report['diagnostic_only']=True
    report['noise_values_are_example_not_frozen_QCS01']=True
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2,allow_nan=False))
