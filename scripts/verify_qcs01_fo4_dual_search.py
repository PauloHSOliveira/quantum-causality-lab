#!/usr/bin/env python3
"""Recompute spectral dual margin from SHA-bound multipliers, no optimizer.

Checks numerical consistency only. Never certifies exact FO infeasibility.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from run_qcs01_fo4_dual_search import sha,source_hashes
from qclab.qcs01_fo4_dual_search import SCHEMA,zero_duals,evaluate_dual
from qclab.qcs01_fo4_orbit_system import make_system,cut_coefficients,MAX_CUTS
from qclab.qcs01_universal_switch_basis import EXPECTED_SELECTION_SHA

def verify(path):
    path=Path(path).resolve()
    r=json.loads(path.read_text())
    if (r.get('schema_version')!=SCHEMA or r.get('basis_selection_sha256')!=EXPECTED_SELECTION_SHA or
        r.get('source_sha256')!=source_hashes() or r.get('qcs01_status')!='UNKNOWN' or
        r.get('fo_feasibility')!='UNKNOWN' or r.get('rigorous_certificate') is not False or
        r.get('conic_solver_executed') is not False or r.get('full_switch_sdp_solved') is not False):
        raise ValueError('Report scientific/provenance contract mismatch')
    status=r.get('status')
    if status in ('PREFLIGHT_NO_SEARCH','SEARCH_STOPPED_BEFORE_FIRST_CUT'):
        if 'witness_file' in r or r.get('metrics') is not None:
            raise ValueError('Unexpected witness for empty search')
        return {'valid_provenance':True,'status':status,'numerical_witness_verified':False,
                'rigorous_certificate':False,'verifier_optimizer_calls':0,'qcs01_status':'UNKNOWN'}
    if status not in ('NUMERIC_SEPARATION_CANDIDATE','NO_POSITIVE_MARGIN_FOUND'):
        raise ValueError('Invalid result status')
    if r.get('scope')!='NUMERIC_DUAL_SEARCH_NECESSARY_SCALAR_CUTS_ONLY':
        raise ValueError('Wrong result scope')
    name=r.get('witness_file')
    if not isinstance(name,str) or Path(name).name!=name or not name.endswith('.dual.npz'):
        raise ValueError('Invalid witness filename')
    witness=path.parent/name
    if not witness.is_file() or witness.stat().st_size>8*1024*1024 or sha(witness)!=r.get('witness_sha256'):
        raise ValueError('Missing, oversized, or modified dual witness')
    system=make_system(ROOT,order=r['order'],eta=r['eta'],lam=r['lambda'])
    d=zero_duals()
    expected={'cut_pairs','cut_directions','weights'}|{f'causal_{i}_{j}' for i,stage in enumerate(d) for j in stage}
    with np.load(witness,allow_pickle=False) as z:
        if set(z.files)!=expected:raise ValueError('Unexpected dual archive keys')
        pairs=z['cut_pairs']
        if pairs.ndim!=2 or pairs.shape[1]!=2 or not 1<=len(pairs)<=MAX_CUTS or pairs.dtype.kind not in 'iu':
            raise ValueError('Invalid cut pair array')
        if pairs.tolist()!=r.get('cut_pairs'):raise ValueError('Cut pairs differ from report')
        keys=tuple(tuple(map(int,p)) for p in pairs)
        if len(set(keys))!=len(keys) or any(p not in system.representatives for p in keys):
            raise ValueError('Invalid orbit representative(s)')
        directions=z['cut_directions']
        if directions.shape!=(len(keys),16,16):raise ValueError('Invalid cut directions')
        weights=z['weights']
        d=tuple({j:z[f'causal_{i}_{j}'] for j in stage} for i,stage in enumerate(d))
    coeff=[cut_coefficients(system,p,y) for p,y in zip(keys,directions)]
    metrics,_=evaluate_dual(coeff,d,weights)
    supplied=r.get('metrics',{})
    for key in ('numeric_weighted_min_eigenvalue','rhs_pairing','numeric_margin','physical_trace'):
        if not np.isclose(supplied.get(key,np.nan),metrics[key],rtol=1e-8,atol=1e-8):
            raise ValueError('Numerical metric mismatch: '+key)
    sector=supplied.get('numeric_sector_weighted_min_eigenvalues',{})
    actual=metrics['numeric_sector_weighted_min_eigenvalues']
    if set(sector)!=set(actual) or any(not np.isclose(sector[j],actual[j],rtol=1e-8,atol=1e-8) for j in actual):
        raise ValueError('Sector spectral metric mismatch')
    positive=metrics['numeric_separation_candidate']
    if supplied.get('rigorous_lower_bound') is not False or supplied.get('numeric_separation_candidate') is not positive:
        raise ValueError('Unsupported certificate claim')
    if (status=='NUMERIC_SEPARATION_CANDIDATE')!=positive:
        raise ValueError('Status does not match recomputed margin')
    return {'valid_provenance':True,'numerical_witness_verified':True,'status':status,
            'numeric_margin':metrics['numeric_margin'],'cut_count':len(keys),
            'rigorous_certificate':False,'verifier_optimizer_calls':0,
            'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report');a=p.parse_args()
    print(json.dumps(verify(a.report),indent=2,allow_nan=False))
