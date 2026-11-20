#!/usr/bin/env python3
"""Independent source-hashed solver-free audit of FO4 reduced causal evidence."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_causal import SCHEMA,SCOPE
from run_qcs01_su2_fo4_causal import SOURCES,run


def verify(filename):
    doc=json.loads(Path(filename).read_text())
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Altered scientific schema/scope')
    if set(doc.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Missing or extra source hashes')
    for name in SOURCES:
        if doc['source_sha256'][name]!=hashlib.sha256((ROOT/name).read_bytes()).hexdigest():
            raise ValueError('Source SHA256 mismatch: '+name)
    if doc.get('solver_executed') is not False or doc.get('fo4_sparse_cvxpy_canonicalized') is not False:
        raise ValueError('False conic execution claim')
    if doc.get('qcs01_status')!='UNKNOWN' or doc.get('basis_equalities_evaluated')!=0:
        raise ValueError('Unsupported QCS01/basis claim')
    expected=run()
    for name,ref in expected.items():
        if name=='resource':continue
        given=doc.get(name)
        if name in ('complex_causal_adjoint','sparse_crosschecks','known_causal_witnesses'):
            _check_numeric_tree(given,ref,name)
        elif given!=ref:
            raise ValueError('Tampered or stale evidence field: '+name)
    resources=doc.get('resource',{})
    if set(resources)!=set(expected['resource']):raise ValueError('Resource provenance incomplete')
    for key in ('rss_highwater_mib_before','rss_highwater_mib_after','tracemalloc_peak_bytes','wall_seconds'):
        if type(resources[key]) not in (int,float) or not np.isfinite(resources[key]) or resources[key]<0:
            raise ValueError('Invalid resource metric')
    if resources.get('rss_is_cumulative') is not True:raise ValueError('Invalid resource reporting')
    return {'valid_numeric_causal_reduced':True,'full_fo4_causal_stages':5,
            'causal_hs_adjoint_absolute_error':expected['complex_causal_adjoint']['absolute_error'],
            'solver_calls':0,'qcs01_status':'UNKNOWN'}


def _check_numeric_tree(actual,expected,path):
    if type(actual)!=type(expected):raise ValueError('Malformed numeric report '+path)
    if isinstance(expected,dict):
        if set(actual)!=set(expected):raise ValueError('Altered report keys '+path)
        for k,v in expected.items():_check_numeric_tree(actual[k],v,path+'.'+str(k))
    elif isinstance(expected,list):
        if len(actual)!=len(expected):raise ValueError('Altered report array '+path)
        for i,(a,b) in enumerate(zip(actual,expected)):_check_numeric_tree(a,b,path+str(i))
    elif isinstance(expected,(float,int)) and type(expected) is not bool:
        if type(actual) not in (int,float) or not np.isfinite(actual) or abs(actual-expected)>1e-9:
            raise ValueError('Tampered numerical metric '+path)
    elif actual!=expected:raise ValueError('Altered scientific statement '+path)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/qcs01-su2-fo4-causal-local.json')
    args=p.parse_args()
    print(json.dumps(verify(args.report),indent=2))
