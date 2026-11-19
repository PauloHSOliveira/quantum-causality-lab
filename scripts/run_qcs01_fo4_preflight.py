#!/usr/bin/env python3
"""Safe QCS-01 four-slot FO six-order preflight; never invokes a conic solver."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_preflight import build_preflight,strict_gate

SOURCES=('src/qclab/qcs01_fo4_preflight.py',
         'scripts/run_qcs01_fo4_preflight.py',
         'scripts/verify_qcs01_fo4_preflight.py')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--ram-budget-gib',type=int,default=8)
    p.add_argument('--max-real-variables',type=int,default=1_000_000)
    p.add_argument('--output',default='evidence/qcs01-fo4-six-orders-preflight-local.json')
    args=p.parse_args()
    result=build_preflight(ROOT/'evidence/basis-35-manifest.json',
        ram_budget_bytes=args.ram_budget_gib*(1024**3),
        max_real_variables=args.max_real_variables)
    result['source_sha256']={path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()
                             for path in SOURCES}
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'scope':result['scope'],
        'orders':[row['type_order'] for row in result['orders']],
        'per_order_psd_block_shapes':result['per_order_capacity']['psd_block_shapes'],
        'per_order_real_parameters':result['per_order_capacity']['n_real_scalar_variables'],
        'gate':[row['gate']['decision'] for row in result['orders']],
        'qcs01_status':result['qcs01_status'],
        'solver_executed':result['solver_executed']},indent=2))

if __name__=='__main__':main()
