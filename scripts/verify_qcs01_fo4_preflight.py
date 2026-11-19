#!/usr/bin/env python3
"""Offline exact-count and provenance verifier, never canonicalizes or solves."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_preflight import build_preflight,SCHEMA,SCOPE,ORDER_TYPES
SOURCES=('src/qclab/qcs01_fo4_preflight.py',
         'scripts/run_qcs01_fo4_preflight.py',
         'scripts/verify_qcs01_fo4_preflight.py')


def verify(path):
    doc=json.loads(Path(path).read_text())
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Invalid scope/schema')
    if set(doc.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Incomplete source manifest')
    for name in SOURCES:
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=doc['source_sha256'][name]:
            raise ValueError('Source SHA-256 mismatch: '+name)
    rows=doc.get('orders')
    if not isinstance(rows,list) or [r.get('type_order') for r in rows]!=list(ORDER_TYPES):
        raise ValueError('Missing/duplicated/reordered FO classes')
    if not all(r['gate']['decision']=='BLOCKED' for r in rows):
        raise ValueError('Unexpected cone execution gate')
    if doc.get('solver_executed') or doc.get('canonicalization_executed'):
        raise ValueError('This report cannot claim a conic solver execution')
    budget=rows[0]['gate']['ram_budget_bytes']
    maximum=rows[0]['gate']['max_real_variables']
    expected=build_preflight(ROOT/'evidence/basis-35-manifest.json',
                              ram_budget_bytes=budget,max_real_variables=maximum)
    expected['source_sha256']=doc['source_sha256']
    if doc!=json.loads(json.dumps(expected,sort_keys=True)):
        raise ValueError('Tampered or stale four-slot FO preflight report')
    # Independent closed-form crosscheck of the largest dimensions.
    dims=doc['per_order_capacity']['psd_block_shapes']
    if dims!=[[8,8],[32,32],[128,128],[512,512],[4096,4096]]:
        raise ValueError('Unexpected four-slot CT Hilbert dimensions')
    if (sum(r[0]**2 for r in dims)!=17056832 or
        sum(v*v for v in (4,16,64,256,1024))!=1118480):
        raise ValueError('Independent four-slot count check failed')
    return {'valid_symbolic_preflight':True,'orders_checked':6,
            'per_order_hermitian_real_variables':17056832,
            'solver_calls':0,'qcs01_status':'UNKNOWN'}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/qcs01-fo4-six-orders-preflight-local.json')
    args=p.parse_args()
    print(json.dumps(verify(args.report),indent=2))
