#!/usr/bin/env python3
"""Hash-checked no-solver re-evaluation of SU2 symmetry & Schur-sector inventory."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_covariance import (SCHEMA,SCOPE,CONVENTIONS_ID,ORDER_TYPES,commutant_inventory)
from run_qcs01_su2_covariance import SOURCES,run


def _compare(a,b,*,path='report'):
    """Cross-runtime tolerance only for recomputed floating-point diagnostics."""
    if isinstance(b,dict):
        if not isinstance(a,dict) or set(a)!=set(b):raise ValueError('Malformed '+path)
        for k in b:_compare(a[k],b[k],path=path+'.'+k)
    elif isinstance(b,list):
        if not isinstance(a,list) or len(a)!=len(b):raise ValueError('Altered '+path)
        for i,(x,y) in enumerate(zip(a,b)):_compare(x,y,path=path+f'[{i}]')
    elif isinstance(b,bool) or b is None or isinstance(b,str):
        if type(a)!=type(b) or a!=b:raise ValueError('Altered '+path)
    elif isinstance(b,(int,float)):
        if type(a) not in (int,float) or not np.isfinite(a) or abs(a-b)>1e-10:
            raise ValueError('Altered numeric '+path)
    else:
        raise ValueError('Unrecognized verifier structure '+path)


def verify(path):
    doc=json.loads(Path(path).read_text())
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE or doc.get('conventions_id')!=CONVENTIONS_ID:
        raise ValueError('Invalid scientific schema/scope/conventions')
    if doc.get('solver_executed') is not False or doc.get('qcs01_status')!='UNKNOWN' or doc.get('full_4096_ct_process_materialized') is not False:
        raise ValueError('Unsupported FO/QCS-01/dense-operator conclusion')
    if doc.get('reduced_causal_and_link_constraints_constructed') is not False:
        raise ValueError('Reduced SDP has not been constructed')
    if doc.get('six_orders')!=list(ORDER_TYPES):raise ValueError('Missing/altered FO orders')
    if set(doc.get('source_sha256',{}))!=set(SOURCES):raise ValueError('Invalid sources manifest')
    for name in SOURCES:
        actual=hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        if doc['source_sha256'][name]!=actual:raise ValueError('Source SHA256 mismatch: '+name)
    expected=run()
    for key in expected:
        if key!='performance':_compare(doc.get(key),expected[key],path=key)
    perf=doc.get('performance',{})
    required=('rss_mib_before','rss_mib_after','tracemalloc_peak_bytes','wall_seconds','rss_cumulative')
    if set(perf)!=set(required) or perf['rss_cumulative'] is not True or any(
        type(perf[k]) not in (float,int) or not np.isfinite(perf[k]) or perf[k]<0 for k in required[:-1]
    ):
        raise ValueError('Malformed performance provenance')
    return {'valid_numeric_covariance':True,'universal_exact_twirling_argument_documented':True,
        'symmetry_reduced_psd_blocks':expected['inventory']['covariant_terminal_block_dims'],
        'real_parameters_in_covariant_commutant':expected['inventory']['covariant_terminal_hermitian_real_variables'],
        'block_dimensions_solver_integrated':False,
        'small_schur_references_checked':3,'verifier_solver_calls':0,
        'qcs01_status':'UNKNOWN'}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/qcs01-su2-covariance-local.json')
    args=p.parse_args()
    print(json.dumps(verify(args.report),indent=2))
