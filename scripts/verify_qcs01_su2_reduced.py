#!/usr/bin/env python3
"""No-solver audit: check source SHA256, recompute Schur and physical link outputs."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from run_qcs01_su2_reduced import run,SOURCES
from qclab.qcs01_su2_reduced import SCHEMA,SCOPE,ORDER_TYPES


def verify(path):
    doc=json.loads(Path(path).read_text())
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Wrong scientific scope/schema')
    if set(doc.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Missing/extra SHA256 source files')
    for name in SOURCES:
        if doc['source_sha256'][name]!=hashlib.sha256((ROOT/name).read_bytes()).hexdigest():
            raise ValueError('Source SHA256 mismatch '+name)
    if doc.get('conic_solver_executed') is not False or doc.get('qcs01_status')!='UNKNOWN':
        raise ValueError('Unsupported scientific claim')
    if doc.get('full_four_slot_causal_map_solver_integrated') is not False or doc.get('finite_basis_pairs_solved')!=0:
        raise ValueError('Unsupported solver/basis claim')
    fresh=run()
    for key in fresh:
        if key=='memory':continue
        if key in ('six_order_physical_probes','small_reduced_causal_probes','schur_gram','spin_covariance_sample'):
            pass
        else:
            if doc.get(key)!=fresh[key]:raise ValueError('Altered report: '+key)
    if not isinstance(doc.get('six_order_physical_probes'),list) or len(doc['six_order_physical_probes'])!=6:
        raise ValueError('Six orders missing')
    for a,b in zip(doc['six_order_physical_probes'],fresh['six_order_physical_probes']):
        if a.get('order')!=b['order'] or a.get('full_4slot_ct_terminal_allocated') is not False:
            raise ValueError('Altered physical order')
        for metric in ('coherent_control_forward_frobenius_error','complex_hs_adjoint_absolute_error','uniform_cptp_external_output_error'):
            x=a.get(metric)
            if type(x) not in (float,int) or not np.isfinite(x) or abs(x-b[metric])>1e-10 or x>1e-10:
                raise ValueError('Tampered physical probe metric '+metric)
    for key in ('small_reduced_causal_probes','schur_gram','spin_covariance_sample'):
        def close(a,b):
            if isinstance(b,dict):return isinstance(a,dict) and set(a)==set(b) and all(close(a[k],b[k]) for k in b)
            if isinstance(b,list):return isinstance(a,list) and len(a)==len(b) and all(close(x,y) for x,y in zip(a,b))
            if isinstance(b,bool) or b is None or isinstance(b,str):return a==b
            return type(a) in (float,int) and np.isfinite(a) and abs(a-b)<1e-10
        if not close(doc.get(key),fresh[key]):raise ValueError('Tampered metric: '+key)
    memory=doc.get('memory',{})
    need={'process_rss_highwater_mib_before','process_rss_highwater_mib_after',
          'python_tracemalloc_peak_bytes','wall_seconds','rss_warning'}
    if set(memory)!=need or any(type(memory[k]) not in (int,float) or not np.isfinite(memory[k]) or memory[k]<0 for k in need if k!='rss_warning'):
        raise ValueError('Malformed memory provenance')
    return {'valid_numeric_su2_reduced_link':True,'orders_checked':6,
            'schur_spin_qubits':10,'max_psd_dim':360,'real_parameters':268736,
            'full_4096_psd_matrix_allocated':False,'solver_calls':0,'qcs01_status':'UNKNOWN'}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report',nargs='?',default='evidence/qcs01-su2-reduced-link-local.json')
    print(json.dumps(verify(p.parse_args().report),indent=2))
