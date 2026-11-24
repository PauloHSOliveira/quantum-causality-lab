#!/usr/bin/env python3
"""Recompute S4.24 trace-slice residuals and dual direction; no optimization.

Independent replay of numerical metrics, using the same validated physical
link/causal operators. Does not certify the optimization history or exact PSD.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from run_qcs01_fo4_augmented import hashes,digest,CACHE_KEYS,SEARCH_KEYS
from qclab.qcs01_fo4_augmented import SCHEMA,residual_metrics,dual_metrics,_limits
from qclab.qcs01_fo4_fw import build_cached,trace_slice_audit,audit
from qclab.qcs01_fo4_dual_search import zero_duals
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA

def _close(actual,expected,key='metric'):
    if isinstance(actual,bool):
        if expected is not actual:raise ValueError('Boolean mismatch: '+key)
    elif isinstance(actual,dict):
        if not isinstance(expected,dict) or set(actual)!=set(expected):raise ValueError('Keys mismatch: '+key)
        for k,v in actual.items():_close(v,expected[k],key+'.'+k)
    elif isinstance(actual,(list,tuple)):
        if not isinstance(expected,(list,tuple)) or len(actual)!=len(expected):raise ValueError('Array mismatch: '+key)
        for i,(v,w) in enumerate(zip(actual,expected)):_close(v,w,key+'.'+str(i))
    elif not isinstance(expected,(int,float)) or isinstance(expected,bool) or not np.isclose(actual,expected,atol=1e-8,rtol=1e-8):
        raise ValueError('Numerical mismatch: '+key)

def verify(path):
    path=Path(path).resolve()
    r=json.loads(path.read_text())
    if (r.get('schema_version')!=SCHEMA or r.get('source_sha256')!=hashes() or
        r.get('basis_selection_sha256')!=EXPECTED_SELECTION_SHA or r.get('qcs01_status')!='UNKNOWN' or
        r.get('fo_feasibility')!='UNKNOWN' or r.get('rigorous_certificate') is not False or
        r.get('conic_solver_executed') is not False):
        raise ValueError('Scientific/provenance contract mismatch')
    status=r.get('status')
    if status=='PREFLIGHT_NO_SEARCH':
        if any(k in r for k in ('witness_file','best_dual','final')):raise ValueError('Unexpected witness')
        return {'valid_provenance':True,'status':status,'verifier_search_calls':0,'qcs01_status':'UNKNOWN'}
    if status not in ('NO_POSITIVE_MARGIN_FOUND','NUMERIC_SEPARATION_CANDIDATE'):
        raise ValueError('Unknown result')
    filename=r.get('witness_file')
    if not isinstance(filename,str) or Path(filename).name!=filename or not filename.endswith('.al.npz'):
        raise ValueError('Bad witness filename')
    witness=path.parent/filename
    if not witness.is_file() or witness.stat().st_size>16*1024**2 or digest(witness)!=r.get('witness_sha256'):
        raise ValueError('Missing, oversized or modified witness')
    system=make_system(ROOT,order=r['order'],eta=r['eta'],lam=r['lambda'])
    config=r['config']
    _limits(**{k:config[k] for k in SEARCH_KEYS})
    cached=build_cached(system,**{k:config[k] for k in CACHE_KEYS})
    if r['pairs']!=[list(p) for p in cached.pairs] or r['kernel_cache_bytes']!=cached.kernel_bytes:
        raise ValueError('Pair inventory mismatch')
    # The history is informational; this verifier does not replay optimization.
    zero=zero_duals()
    expected={f'{k}_{j}' for k in ('primal','initial') for j in range(6)}
    expected|={f'dual_causal_{i}_{j}' for i,stage in enumerate(zero) for j in stage}
    expected.add('dual_switch')
    with np.load(witness,allow_pickle=False) as z:
        if set(z.files)!=expected:raise ValueError('Unexpected witness sectors')
        x={j:z[f'primal_{j}'] for j in range(6)}
        initial={j:z[f'initial_{j}'] for j in range(6)}
        causal=tuple({j:z[f'dual_causal_{i}_{j}'] for j in stage} for i,stage in enumerate(zero))
        switch=z['dual_switch']
    for blocks in (x,initial):
        if not trace_slice_audit(blocks)['valid_numeric']:raise ValueError('Invalid PSD trace-slice witness')
    for stage,template in zip(causal,zero):
        for j,v in stage.items():
            if v.shape!=template[j].shape or not np.isfinite(v).all() or np.linalg.norm(v-v.conj().T,'fro')>1e-9:
                raise ValueError('Invalid Hermitian causal dual direction')
    if (switch.shape!=(len(cached.pairs),16,16) or not np.isfinite(switch).all() or
        np.linalg.norm(switch-switch.conj().transpose(0,2,1))>1e-9):
        raise ValueError('Invalid Hermitian switch dual direction')
    for key,blocks in [('initial',initial),('final',x)]:
        _close(residual_metrics(cached,blocks),r[key],key)
    d=dual_metrics(cached,(causal,switch))
    _close(d,r['best_dual'],'best_dual')
    check=audit(cached,x)
    _close(check,r['primal_audit'],'primal_audit')
    if (status=='NUMERIC_SEPARATION_CANDIDATE')!=d['numeric_separation_candidate']:
        raise ValueError('Separation status mismatch')
    return {'valid_provenance':True,'numerical_witness_verified':True,'status':status,
            'weighted_residual_norm':r['final']['weighted_residual_norm'],
            'signed_numeric_lower_bound':d['signed_numeric_lower_bound'],
            'max_switch_frobenius_residual':check['max_switch_frobenius_residual'],
            'max_causal_residual':check['causal']['max_causal_block_frobenius_residual'],
            'causal_valid_numeric':check['causal']['valid_numeric'],
            'pairs_checked':len(cached.pairs),'rigorous_certificate':False,
            'verifier_search_calls':0,'optimization_history_verified':False,
            'warm_start_origin_independently_verified':False,
            'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report');a=p.parse_args()
    print(json.dumps(verify(a.report),indent=2,allow_nan=False))
