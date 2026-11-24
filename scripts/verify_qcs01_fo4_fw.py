#!/usr/bin/env python3
"""Recompute S4.23 primal residual and numerical separation, no search."""
import argparse,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from run_qcs01_fo4_fw import hashes,digest
from qclab.qcs01_fo4_fw import SCHEMA,build_cached,evaluate,audit,trace_slice_audit
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA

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
    if not isinstance(filename,str) or Path(filename).name!=filename or not filename.endswith('.fw.npz'):
        raise ValueError('Bad witness filename')
    witness=path.parent/filename
    if not witness.is_file() or witness.stat().st_size>12*1024**2 or digest(witness)!=r.get('witness_sha256'):
        raise ValueError('Missing, oversized or modified witness')
    system=make_system(ROOT,order=r['order'],eta=r['eta'],lam=r['lambda'])
    config=r['config']
    cached=build_cached(system,**{k:config[k] for k in ('pair_count','switch_weight','causal_weight','balance_stages','cache_limit_mib')})
    if r['pairs']!=[list(p) for p in cached.pairs] or r['kernel_cache_bytes']!=cached.kernel_bytes:
        raise ValueError('Cached pair inventory mismatch')
    with np.load(witness,allow_pickle=False) as z:
        if set(z.files)!={f'{k}_{j}' for k in ('primal','dual_source') for j in range(6)}:
            raise ValueError('Unexpected witness sectors')
        x={j:z[f'primal_{j}'] for j in range(6)}
        dual={j:z[f'dual_source_{j}'] for j in range(6)}
    if not trace_slice_audit(x)['valid_numeric'] or not trace_slice_audit(dual)['valid_numeric']:
        raise ValueError('Invalid numeric trace-slice witness')
    for key,blocks in [('final',x),('best_dual',dual)]:
        metrics,_,_=evaluate(cached,blocks)
        for name in ('weighted_residual_norm','objective_half_squared','raw_dual_margin','signed_numeric_lower_bound','fw_gap'):
            if not np.isclose(r[key].get(name,np.nan),metrics[name],atol=1e-8,rtol=1e-8):
                raise ValueError('Recomputed metric mismatch: '+name)
        if r[key].get('rigorous_bound') is not False or r[key].get('numeric_separation_candidate') is not metrics['numeric_separation_candidate']:
            raise ValueError('Unsupported bound claim')
    check=audit(cached,x)
    supplied=r['primal_audit']
    if not np.isclose(supplied.get('max_switch_frobenius_residual',np.nan),check['max_switch_frobenius_residual'],atol=1e-8,rtol=1e-8):
        raise ValueError('Switch residual mismatch')
    for name in ('pairs_checked','all_orbits_checked','numeric_candidate_matches_all_orbits','rigorous_certificate'):
        if supplied.get(name)!=check[name]:raise ValueError('Candidate audit mismatch: '+name)
    if (status=='NUMERIC_SEPARATION_CANDIDATE')!=metrics['numeric_separation_candidate']:
        raise ValueError('Separation status mismatch')
    return {'valid_provenance':True,'numerical_witness_verified':True,'status':status,
            'weighted_residual_norm':r['final']['weighted_residual_norm'],
            'signed_numeric_lower_bound':metrics['signed_numeric_lower_bound'],
            'max_switch_frobenius_residual':check['max_switch_frobenius_residual'],
            'max_causal_residual':check['causal']['max_causal_block_frobenius_residual'],
            'pairs_checked':len(cached.pairs),'rigorous_certificate':False,
            'verifier_search_calls':0,'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report');a=p.parse_args()
    print(json.dumps(verify(a.report),indent=2,allow_nan=False))
