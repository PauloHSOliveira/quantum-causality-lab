#!/usr/bin/env python3
"""Run bounded S4.22 adaptive cut/spectral dual search; default is preflight."""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA
from qclab.qcs01_fo4_dual_search import SCHEMA,search

SOURCE_FILES=(
    'src/qclab/qcs01_fo4_dual_search.py',
    'src/qclab/qcs01_fo4_orbit_system.py',
    'src/qclab/qcs01_fo4_pair_operator.py',
    'src/qclab/qcs01_su2_fo4_causal.py',
    'src/qclab/qcs01_su2_reduced.py',
    'src/qclab/qcs01_su2_covariance.py',
    'src/qclab/qcs01_switch_fo4.py',
    'src/qclab/qcs01_universal_switch_basis.py',
    'src/qclab/exact.py',
    'src/qclab/basis.py',
)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def source_hashes():
    return {p:sha(ROOT/p) for p in SOURCE_FILES}

def write_json(path,r):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n')
    os.replace(tmp,path)

def save_result(path,system,result,config):
    path=Path(path).resolve();path.parent.mkdir(parents=True,exist_ok=True)
    report={'schema_version':SCHEMA,'scope':'NUMERIC_DUAL_SEARCH_NECESSARY_SCALAR_CUTS_ONLY',
            'order':system.order,'eta':system.eta,'lambda':system.lam,
            'basis_selection_sha256':EXPECTED_SELECTION_SHA,'source_sha256':source_hashes(),
            'search_config':config,'history':result['history'],
            'wall_seconds':result['wall_seconds'],'soft_deadline_reached':result['soft_deadline_reached'],
            'scan_pool_pairs':result['scan_pool_pairs'],
            'rigorous_certificate':False,'full_switch_sdp_solved':False,
            'conic_solver_executed':False,'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
    metrics=result['metrics']
    if metrics is None:
        report['status']='SEARCH_STOPPED_BEFORE_FIRST_CUT'
        report['metrics']=None
    else:
        witness=path.with_suffix('.dual.npz')
        if witness==path:raise ValueError('Report must not use .dual.npz extension')
        tmp=witness.with_name(witness.name+'.tmp')
        cuts=result['cuts']
        data={'cut_pairs':np.array([p for p,y in cuts],dtype=np.int64),
              'cut_directions':np.stack([y for p,y in cuts]),
              'weights':np.asarray(result['weights'],float)}
        for i,stage in enumerate(result['causal_duals']):
            for j,x in stage.items():data[f'causal_{i}_{j}']=x
        with tmp.open('wb') as f:np.savez_compressed(f,**data)
        os.replace(tmp,witness)
        report.update({'status':'NUMERIC_SEPARATION_CANDIDATE' if metrics['numeric_separation_candidate'] else
                       'NO_POSITIVE_MARGIN_FOUND',
                       'metrics':metrics,'cut_pairs':[list(p) for p,y in cuts],
                       'witness_file':witness.name,'witness_sha256':sha(witness)})
    write_json(path,report)
    return report

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--order',choices=ORDER_TYPES,default='ABAB')
    p.add_argument('--eta',type=float,default=.5)
    p.add_argument('--lam',type=float,default=.5)
    p.add_argument('--run-search',action='store_true')
    p.add_argument('--rounds',type=int,default=2)
    p.add_argument('--iterations',type=int,default=20)
    p.add_argument('--scan-pairs',type=int,default=8)
    p.add_argument('--max-seconds',type=float,default=180)
    p.add_argument('--output',default='evidence/s422-abab-dual-search.json')
    a=p.parse_args()
    if Path(a.output).suffix!='.json':p.error('Use .json report filename')
    system=make_system(ROOT,order=a.order,eta=a.eta,lam=a.lam)
    config={'rounds':a.rounds,'iterations':a.iterations,'scan_pairs':a.scan_pairs,'max_seconds':a.max_seconds}
    if not a.run_search:
        report={'schema_version':SCHEMA,'status':'PREFLIGHT_NO_SEARCH',
                'order':system.order,'eta':system.eta,'lambda':system.lam,
                'basis_selection_sha256':EXPECTED_SELECTION_SHA,
                'source_sha256':source_hashes(),'orbit_count':len(system.representatives),
                'search_config':config,'rigorous_certificate':False,
                'conic_solver_executed':False,'full_switch_sdp_solved':False,
                'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
        write_json(a.output,report)
    else:
        print('Starting spectral dual search (soft deadline; no conic solver).',file=sys.stderr,flush=True)
        result=search(system,**config,on_round=lambda r:print(json.dumps(r),file=sys.stderr,flush=True))
        report=save_result(a.output,system,result,config)
    print(json.dumps(report,indent=2,allow_nan=False))

if __name__=='__main__':main()
