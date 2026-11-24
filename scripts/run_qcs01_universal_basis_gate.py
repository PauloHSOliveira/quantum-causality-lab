#!/usr/bin/env python3
"""Sprint 4.19: frozen A5 exact two-copy basis certificate gate."""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_universal_switch_basis import exact_basis_gate

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--recompute-exact',action='store_true',
                   help='Recompute the exact Q(sqrt5) rank/35x60 reconstruction; may be slow')
    p.add_argument('--output',default='evidence/s419-exact-basis-gate.json')
    a=p.parse_args()
    report=exact_basis_gate(ROOT,recompute_exact=a.recompute_exact)
    report['solver_executed']=False
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2,allow_nan=False))
