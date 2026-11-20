#!/usr/bin/env python3
"""10-spin SU2 reduced FO4 link, adjoint, and small causal audits; no solver."""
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
from qclab.qcs01_su2_covariance import choi_of_kraus
from qclab.qcs01_su2_reduced import (
    SCHEMA,SCOPE,ORDER_TYPES,inventory,basis_validation,spin_covariance_sample,
    link_kernel,link_forward,link_adjoint,reduced_pairing,uniform_fo_blocks,
    coherent_control_bypass_blocks,independent_control_bypass_unitary_choi,
    causal_small,causal_adjoint_small)
from qclab.qcs01_fo4_preflight import validated_basis_manifest

SOURCES=('src/qclab/qcs01_su2_covariance.py',
         'src/qclab/qcs01_fo4_terminal_elimination.py',
         'src/qclab/qcs01_fo4_preflight.py',
         'evidence/basis-35-manifest.json',
         'src/qclab/qcs01_su2_reduced.py',
         'src/qclab/qcs01_su2_reduced_sdp.py',
         'scripts/run_qcs01_su2_reduced.py',
         'scripts/verify_qcs01_su2_reduced.py',
         'scripts/run_qcs01_su2_reduced_sdp.py',
         'scripts/verify_qcs01_su2_reduced_sdp.py',
         'tests/test_qcs01_su2_reduced.py')


def rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


def run():
    reference=validated_basis_manifest(ROOT/'evidence/basis-35-manifest.json')
    before=rss_mib();tracemalloc.start();start=time.perf_counter()
    basis=basis_validation(4)
    covariance=spin_covariance_sample(4)
    inv=inventory(4)
    if inv['max_psd_dim']!=360 or inv['real_parameters']!=268736:
        raise AssertionError('Unexpected SU2 10-spin cone dimensions')
    H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
    S=np.diag([1,1j]).astype(complex)
    a=choi_of_kraus([H]);b=choi_of_kraus([S])
    coherent=coherent_control_bypass_blocks(4)
    depolarized=uniform_fo_blocks(4)
    controls=[]
    rng=np.random.default_rng(412)
    Y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    for order in ORDER_TYPES:
        unitaries=[H if t=='A' else S for t in order]
        slots=[a if t=='A' else b for t in order]
        kernel=link_kernel(slots,n_slots=4)
        link=link_forward(coherent,kernel)
        expected=independent_control_bypass_unitary_choi(unitaries)
        forward_err=float(np.linalg.norm(link-expected,'fro'))
        dual=link_adjoint(Y,kernel)
        adj_err=float(abs(np.vdot(link,Y)-reduced_pairing(coherent,dual)))
        uniform_out=link_forward(depolarized,kernel)
        uniform_err=float(np.linalg.norm(uniform_out-np.eye(16)/4,'fro'))
        if max(forward_err,adj_err,uniform_err)>1e-10:
            raise RuntimeError('Physical full-ten-spin link benchmark failed')
        controls.append({'order':order,'full_4slot_ct_terminal_allocated':False,
                         'coherent_control_forward_frobenius_error':forward_err,
                         'complex_hs_adjoint_absolute_error':adj_err,
                         'uniform_cptp_external_output_error':uniform_err})
    small=[]
    for n in (1,2):
        rng=np.random.default_rng(412+n)
        blocks=uniform_fo_blocks(n)
        constraints=causal_small(n,blocks)
        residuals=[float(np.linalg.norm(x-(np.eye(4) if k==0 else 0),'fro'))
                   for k,x in enumerate(constraints)]
        random_blocks={j:rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)
                       for j,x in blocks.items()}
        values=causal_small(n,random_blocks)
        multipliers=tuple(rng.normal(size=t.shape)+1j*rng.normal(size=t.shape) for t in values)
        reduced_dual=causal_adjoint_small(n,multipliers)
        hs_error=float(abs(sum(np.vdot(x,y) for x,y in zip(values,multipliers))-
                           reduced_pairing(random_blocks,reduced_dual)))
        if max(*residuals,hs_error)>1e-10:raise AssertionError('Small reduced causal adjoint failed')
        small.append({'n_slots':n,'causal_frobenius_residuals':residuals,
                      'causal_adjoint_absolute_error':hs_error})
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    return {'schema_version':SCHEMA,'scope':SCOPE,
            'status':'TEN_SPIN_SCHUR_LINK_AND_ADJOINT_NUMERIC_PASS; ONE_SLOT_CONIC_PENDING',
            'ct_external_dimension':4,'all_four_physical_slots_distinct':True,
            'full_four_slot_fo_cone_reduced_link_only':True,
            'full_four_slot_causal_map_solver_integrated':False,
            'finite_basis_pairs_solved':0,
            'frozen_basis_reference':reference,
            'commutant_inventory':inv,'schur_gram':basis,
            'spin_covariance_sample':covariance,
            'six_order_physical_probes':controls,
            'small_reduced_causal_probes':small,
            'memory':{'process_rss_highwater_mib_before':before,
                      'process_rss_highwater_mib_after':rss_mib(),
                      'python_tracemalloc_peak_bytes':peak,
                      'wall_seconds':time.perf_counter()-start,
                      'rss_warning':'ru_maxrss cumulative; excludes attribution to a single tensor operation'},
            'conic_solver_executed':False,'qcs01_status':'UNKNOWN'}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',default='evidence/qcs01-su2-reduced-link-local.json')
    args=p.parse_args()
    report=run()
    report['source_sha256']={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in SOURCES}
    dest=Path(args.output);dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(dest),'scope':SCOPE,
                      'max_psd_dim':report['commutant_inventory']['max_psd_dim'],
                      'real_parameters':report['commutant_inventory']['real_parameters'],
                      'gram_error':report['schur_gram']['gram_frobenius_error'],
                      'max_forward_error':max(x['coherent_control_forward_frobenius_error'] for x in report['six_order_physical_probes']),
                      'max_adjoint_error':max(x['complex_hs_adjoint_absolute_error'] for x in report['six_order_physical_probes']),
                      'memory':report['memory'],'qcs01_status':'UNKNOWN'},indent=2))


if __name__=='__main__':main()
