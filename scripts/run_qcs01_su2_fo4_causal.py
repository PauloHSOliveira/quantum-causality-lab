#!/usr/bin/env python3
"""Full FOUR SLOT covariant-FO causal A/A* audit, no SDP or dense 4096 W."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time
import tracemalloc
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_causal import (
    SCHEMA,SCOPE,capacity,causal_hs_verify,causal_rhs,causal_residuals,
    paths,trace_last,append_identity
)
from qclab.qcs01_su2_fo4_sparse_sdp import (
    elementary_maps,numeric_sparse_apply,sparse_inventory,
    analytic_identity_calibration
)
from qclab.qcs01_su2_reduced import uniform_fo_blocks,coherent_control_bypass_blocks
from qclab.qcs01_fo4_preflight import validated_basis_manifest

SOURCES=(
    'src/qclab/qcs01_su2_fo4_causal.py',
    'src/qclab/qcs01_su2_fo4_sparse_sdp.py',
    'scripts/run_qcs01_su2_fo4_causal.py',
    'scripts/verify_qcs01_su2_fo4_causal.py',
    'scripts/run_qcs01_su2_fo4_causal_sdp.py',
    'scripts/verify_qcs01_su2_fo4_causal_sdp.py',
    'tests/test_qcs01_su2_fo4_causal.py',
    'tests/test_qcs01_su2_fo4_sparse_sdp.py',
)


def _rss():
    val=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return val/(1024**2) if sys.platform=='darwin' else val/1024


def run(seed=413):
    basis=validated_basis_manifest(ROOT/'evidence/basis-35-manifest.json')
    start=time.perf_counter();rss0=_rss();tracemalloc.start()
    witness_reports={}
    for name,fun in [('uniform',uniform_fo_blocks),('coherent_control_bypass',coherent_control_bypass_blocks)]:
        x={2*j:v for j,v in fun(4).items()}
        w=causal_residuals(x)
        if not w['valid_numeric']:raise AssertionError('Bad known FO4 causal witness')
        witness_reports[name]=w
    rng=np.random.default_rng(seed)
    X={j:rng.normal(size=(4*len(p),4*len(p)))+1j*rng.normal(size=(4*len(p),4*len(p)))
       for j,p in paths(10).items()}
    ys=[{j:rng.normal(size=(2*len(p),2*len(p)))+1j*rng.normal(size=(2*len(p),2*len(p)))
         for j,p in paths(n).items()} for n in (1,3,5,7,9)]
    adj=causal_hs_verify(X,ys)
    if adj['absolute_error']>1e-9:raise AssertionError('Full FO4 block-coordinate HS adjoint failed')
    sparse_checks=[]
    for n in (2,4,6,8,10):
        c=2 if n==10 else 1
        values={j:rng.normal(size=(2**c*len(p),2**c*len(p)))+1j*rng.normal(size=(2**c*len(p),2**c*len(p)))
                for j,p in paths(n).items()}
        dense=trace_last(values,n,c,trace_control=n==10)
        sparse=numeric_sparse_apply(values,n,c,'trace_last',n==10)
        err=max(float(np.linalg.norm(dense[j]-sparse[j],'fro')) for j in dense)
        if err>1e-10:raise AssertionError('Sparse trace kernel not equivalent')
        sparse_checks.append({'n_spin':n,'kind':'trace_last','max_frobenius_error':err})
        if n!=10:
            dense=append_identity(values,n,c)
            sparse=numeric_sparse_apply(values,n,c,'append_identity')
            err=max(float(np.linalg.norm(dense[j]-sparse[j],'fro')) for j in dense)
            if err>1e-10:raise AssertionError('Sparse append identity mismatch')
            sparse_checks.append({'n_spin':n,'kind':'append_identity','max_frobenius_error':err})
    H,control,bound=analytic_identity_calibration(4)
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    return {'schema_version':SCHEMA,'scope':SCOPE,
            'status':'FO4_COVARIANT_CAUSAL_A_AND_ADJOINT_NUMERIC_VALIDATED; NO_SDP',
            'conventions_id':'QCL-MATH-001/v0.2.1',
            'basis_reference':basis,'basis_equalities_evaluated':0,
            'inventory':capacity(),'sparse_inventory':sparse_inventory(4),
            'known_causal_witnesses':witness_reports,
            'complex_causal_adjoint':adj,'sparse_crosschecks':sparse_checks,
            'analytic_identity_calibration_bound':16.,
            'analytic_identity_calibration_primal_objective':bound,
            'all_six_fixed_order_types_have_same_causal_map':True,
            'fo4_sparse_cvxpy_canonicalized':False,
            'solver_executed':False,'qcs01_status':'UNKNOWN',
            'resource':{'rss_highwater_mib_before':rss0,
                        'rss_highwater_mib_after':_rss(),
                        'tracemalloc_peak_bytes':peak,
                        'wall_seconds':time.perf_counter()-start,
                        'rss_is_cumulative':True}}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',default='evidence/qcs01-su2-fo4-causal-local.json')
    args=p.parse_args()
    report=run()
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    dest=Path(args.output);dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(dest),'status':report['status'],
        'max_causal_residual':max(x['max_causal_block_frobenius_residual'] for x in report['known_causal_witnesses'].values()),
        'causal_adjoint_error':report['complex_causal_adjoint']['absolute_error'],
        'covariant_variables':report['inventory']['terminal_layout']['real_hermitian_variables'],
        'sparse_csr_nonzeros':report['sparse_inventory']['csr_nonzero_coefficients'],
        'sparse_csr_storage_bytes':report['sparse_inventory']['csr_storage_bytes'],
        'resources':report['resource'],'solver_executed':False,'qcs01_status':'UNKNOWN'},indent=2))

if __name__=='__main__':main()
