#!/usr/bin/env python3
"""S4.24 bounded augmented-Lagrangian search. Preflight by default."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_orbit_system import make_system,capacity
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_fo4_fw import build_cached,trace_slice_audit
from qclab.qcs01_fo4_augmented import SCHEMA,run,_limits
from qclab.qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA
from run_qcs01_fo4_dual_search import write_json
from run_qcs01_fo4_fw import FILES,digest
from verify_qcs01_fo4_fw import verify as verify_fw

SOURCE_FILES=FILES+('src/qclab/qcs01_fo4_augmented.py','scripts/run_qcs01_fo4_augmented.py',
                    'scripts/verify_qcs01_fo4_augmented.py')

def hashes():
    return {p:digest(ROOT/p) for p in SOURCE_FILES}

def load_warm_start(path,cached):
    """Verified S4.23 primal iterate, same order/noises/pair inventory only.

    Different scaling is allowed: the physical blocks have identical meaning.
    The old dual multipliers are not reused.
    """
    path=Path(path).resolve()
    checked=verify_fw(path)
    r=json.loads(path.read_text())
    if checked.get('numerical_witness_verified') is not True:
        raise ValueError('Warm start must be a verified S4.23 witness, not preflight')
    if (r['order']!=cached.system.order or r['eta']!=cached.system.eta or
        r['lambda']!=cached.system.lam or r['pairs']!=[list(p) for p in cached.pairs]):
        raise ValueError('Warm-start physical problem differs')
    witness=path.parent/r['witness_file']
    with np.load(witness,allow_pickle=False) as z:
        blocks={j:z[f'primal_{j}'] for j in range(6)}
    if not trace_slice_audit(blocks)['valid_numeric']:
        raise ValueError('Invalid warm-start trace slice')
    return blocks,{'source_schema':r['schema_version'],'source_report_sha256':digest(path),
                   'source_witness_sha256':digest(witness),'source_report_name':path.name,
                   'source_causal_validity_not_assumed':True}

def save_result(path,cached,result,config,warm_start=None):
    path=Path(path).resolve()
    if path.suffix!='.json':raise ValueError('Expected JSON report')
    path.parent.mkdir(parents=True,exist_ok=True)
    witness=path.with_suffix('.al.npz')
    arrays={f'{key}_{j}':v for key,blocks in [('primal',result['primal']),('initial',result['initial_primal'])]
            for j,v in blocks.items()}
    causal,switch=result['dual_direction']
    arrays['dual_switch']=switch
    for i,stage in enumerate(causal):
        for j,v in stage.items():arrays[f'dual_causal_{i}_{j}']=v
    tmp=witness.with_name(witness.name+'.tmp')
    with tmp.open('wb') as f:np.savez_compressed(f,**arrays)
    os.replace(tmp,witness)
    d=result['best_dual']
    report={'schema_version':SCHEMA,'status':('NUMERIC_SEPARATION_CANDIDATE' if d['numeric_separation_candidate']
                                             else 'NO_POSITIVE_MARGIN_FOUND'),
            'order':cached.system.order,'eta':cached.system.eta,'lambda':cached.system.lam,
            'basis_selection_sha256':EXPECTED_SELECTION_SHA,'source_sha256':hashes(),
            'config':config,'warm_start':warm_start,'pairs':[list(p) for p in cached.pairs],
            'kernel_cache_bytes':cached.kernel_bytes,
            'initial':result['initial'],'final':result['final'],'best_dual':d,
            'history':result['history'],'inner_steps_completed':result['inner_steps_completed'],
            'outer_iterations_completed':result['outer_iterations_completed'],
            'wall_seconds':result['wall_seconds'],'soft_deadline_reached':result['soft_deadline_reached'],
            'primal_audit':result['primal_audit'],'witness_file':witness.name,
            'witness_sha256':digest(witness),'rigorous_certificate':False,
            'conic_solver_executed':False,'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
    write_json(path,report)
    return report

CACHE_KEYS=('pair_count','switch_weight','causal_weight','balance_stages','cache_limit_mib')
SEARCH_KEYS=('outer','inner','rho','rho_max','growth','progress_ratio','max_seconds')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--order',choices=ORDER_TYPES,default='ABAB')
    p.add_argument('--eta',type=float,default=.5)
    p.add_argument('--lam',type=float,default=.5)
    p.add_argument('--run-search',action='store_true')
    p.add_argument('--pairs',type=int,choices=range(1,78),default=8)
    p.add_argument('--outer',type=int,default=5)
    p.add_argument('--inner',type=int,default=20)
    p.add_argument('--rho',type=float,default=1.)
    p.add_argument('--rho-max',type=float,default=100.)
    p.add_argument('--growth',type=float,default=2.)
    p.add_argument('--progress-ratio',type=float,default=.75)
    p.add_argument('--switch-weight',type=float,default=1.)
    p.add_argument('--causal-weight',type=float,default=1.)
    p.add_argument('--balance-stages',action='store_true')
    p.add_argument('--cache-limit-mib',type=int,default=384)
    p.add_argument('--max-seconds',type=float,default=180.)
    p.add_argument('--warm-start',type=Path)
    p.add_argument('--output',default='evidence/s424-abab-al.json')
    a=p.parse_args()
    if Path(a.output).suffix!='.json':p.error('Use .json report filename')
    if a.warm_start and not a.run_search:p.error('--warm-start requires --run-search')
    config={'pair_count':a.pairs,**{k:getattr(a,k) for k in CACHE_KEYS[1:]+SEARCH_KEYS}}
    _limits(**{k:config[k] for k in SEARCH_KEYS})
    system=make_system(ROOT,order=a.order,eta=a.eta,lam=a.lam)
    if not a.run_search:
        report={'schema_version':SCHEMA,'status':'PREFLIGHT_NO_SEARCH',
                'order':system.order,'eta':system.eta,'lambda':system.lam,
                'basis_selection_sha256':EXPECTED_SELECTION_SHA,'source_sha256':hashes(),
                'config':config,'estimated_kernel_cache_bytes':a.pairs*capacity()['shared_complex_kernel_bytes_per_pair'],
                'rigorous_certificate':False,'conic_solver_executed':False,
                'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
        write_json(a.output,report)
    else:
        import psutil
        # Payload check + headroom, not a hard RSS limit.
        if psutil.virtual_memory().available<(a.cache_limit_mib+1024)*1024**2:
            p.error('Insufficient available memory for kernel cache and headroom')
        cached=build_cached(system,**{k:config[k] for k in CACHE_KEYS})
        initial,origin=load_warm_start(a.warm_start,cached) if a.warm_start else (None,None)
        result=run(cached,**{k:config[k] for k in SEARCH_KEYS},initial=initial,
                   on_progress=lambda row:print(json.dumps(row,allow_nan=False),file=sys.stderr,flush=True))
        report=save_result(a.output,cached,result,config,origin)
    print(json.dumps(report,indent=2,allow_nan=False))

if __name__=='__main__':main()
