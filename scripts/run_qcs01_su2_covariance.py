#!/usr/bin/env python3
"""Solver-free SU2 covariance and Schur-Weyl reduction evidence; NOT QCS-01 SDP."""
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
from qclab.qcs01_su2_covariance import (
    SCHEMA,SCOPE,CONVENTIONS_ID,ORDER_TYPES,commutant_inventory,
    su2,pseudoreality_error,slot_action,noisy_unitary_choi,covariant_choi,
    external_action,switch_choi,process_actions,transform_process,
    link_one_slot,small_schur_check,twirl_two_processes,
)
from qclab.qcs01_fo4_terminal_elimination import FOLayout,explicit_memoryless_terminal,equality_residuals

SOURCES=(
 'src/qclab/qcs01_su2_covariance.py',
 'scripts/run_qcs01_su2_covariance.py',
 'scripts/verify_qcs01_su2_covariance.py',
 'tests/test_qcs01_su2_covariance.py',
)
FROZEN_SELECTION='87b029c74932768dc4fdaff8a8ceaf6f63e9da42bac8d32691b35572a9d6cd60'
FROZEN_INDICES=(0,1,3,6,8,9,13,15,16,19,20,21,23,26,27,28,29,30,31,32,33,38,40,41,42,44,45,46,48,51,52,53,57,58,59)


def basis_reference():
    path=ROOT/'evidence/basis-35-manifest.json'
    raw=path.read_bytes()
    doc=json.loads(raw)
    if doc.get('basis_id')!='QCL-A5-BASIS-35-v1' or doc.get('rank')!=35 or doc.get('basis_matrix_shape')!=[100,35] or doc.get('selection_sha256')!=FROZEN_SELECTION or tuple(doc.get('rotation_indices_zero_based_ordered',()))!=FROZEN_INDICES:
        raise ValueError('Basis35 frozen manifest mismatch')
    return {'selection_sha256':FROZEN_SELECTION,'manifest_file_sha256':hashlib.sha256(raw).hexdigest(),
            'n_basis_per_channel':35,'pair_count':1225,
            'basis_exact_rank_in_this_sprint':'REFERENCE_EXISTING_EVIDENCE_ONLY',
            'basis_grid_invariant':'NOT_ESTABLISHED',
            'grid_evaluations':0}


def rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


def diagnostics():
    """Deterministic six-order-free covariance probes (physics is type-blind)."""
    v=su2([.7,.1,.3,.2]);a=su2([.1,.2,.9,-.5]);b=su2([.1,.3,.2,.8])
    eta=.23;lam=.39
    va=v@a@v.conj().T;vb=v@b@v.conj().T
    rslot=slot_action(v)
    j=noisy_unitary_choi(a,eta)
    channel_err=float(np.linalg.norm(covariant_choi(j,v)-noisy_unitary_choi(va,eta),'fro'))
    ext=external_action(v)
    target=switch_choi(a,b,eta,lam)
    target_rot=switch_choi(va,vb,eta,lam)
    switch_err=float(np.linalg.norm(target_rot-ext@target@ext.conj().T,'fro'))
    layout=FOLayout(n_slots=1,d_p=4,d_f=4)
    w=explicit_memoryless_terminal(layout)
    wrot=transform_process(w,v,1,d_p=4,d_f=4)
    fo_causal=equality_residuals(wrot,layout)
    left=link_one_slot(wrot,covariant_choi(j,v))
    right=ext@link_one_slot(w,j)@ext.conj().T
    link_err=float(np.linalg.norm(left-right,'fro'))
    scalar_four=FOLayout(n_slots=4,d_p=1,d_f=1)
    small=explicit_memoryless_terminal(scalar_four)
    finite_rotations=(su2([1,0,0,0]),v,su2([.41,-.2,.4,.7]))
    mean=twirl_two_processes(small,finite_rotations,4,d_p=1,d_f=1)
    twirl_causal=equality_residuals(mean,scalar_four)
    schur=[small_schur_check(n,v) for n in (2,4,6)]
    results={'pseudoreality_error':pseudoreality_error(v),
             'noisy_channel_covariance_error':channel_err,
             'switch_target_covariance_error':switch_err,
             'one_slot_link_covariance_error':link_err,
             'one_slot_rotated_fo_causality':fo_causal,
             'four_slot_scalar_finite_average_fo_causality':twirl_causal,
             'finite_rotation_average_is_haar_twirling':False,
             'schur_small_reference':schur}
    if max(results[k] for k in ('pseudoreality_error','noisy_channel_covariance_error',
        'switch_target_covariance_error','one_slot_link_covariance_error'))>1e-10:
        raise AssertionError('SU(2) covariance identity failed')
    if not fo_causal['valid_numeric'] or not twirl_causal['valid_numeric']:
        raise AssertionError('FO trace equalities not preserved under SU2 conjugation')
    if not all(x['valid_numeric'] for x in schur):
        raise AssertionError('CG/Schur reduced-block test failed')
    return results


def run():
    before=rss_mib();start=time.perf_counter();tracemalloc.start()
    evidence=diagnostics()
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    return {'schema_version':SCHEMA,'scope':SCOPE,'conventions_id':CONVENTIONS_ID,
        'status':'UNIVERSAL_SU2_SYMMETRY_AND_COMMUTANT_DERIVED_SMALL_FIXTURES_NUMERIC_PASS; NO_SDP',
        'claim_scope':'UNIVERSAL_EXACT_EQUALITY_OF_NOISY_UNITARIES_WITH_FIXED_DEPOLARIZING_NOISE',
        'mathematical_basis':'CPTP comb conjugation invariance; exact universal family closure under simultaneous target conjugation; SU2 Haar average; Schur-Weyl for 10 spin-half factors plus 2 trivial controls',
        'inventory':commutant_inventory(),
        'basis_reference':basis_reference(),
        'six_orders':list(ORDER_TYPES),
        'diagnostics':evidence,
        'performance':{'rss_mib_before':before,'rss_mib_after':rss_mib(),
                       'tracemalloc_peak_bytes':peak,'wall_seconds':time.perf_counter()-start,
                       'rss_cumulative':True},
        'n_full_ct_sdp_solver_calls':0,
        'full_4096_ct_process_materialized':False,
        'full_1024_spin_schur_transform_materialized':False,
        'reduced_causal_and_link_constraints_constructed':False,
        'solver_executed':False,'qcs01_status':'UNKNOWN',
        'fo_feasibility':'UNKNOWN','mix_feasibility':'UNKNOWN','qc_cc_feasibility':'UNKNOWN'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='evidence/qcs01-su2-covariance-local.json')
    args=parser.parse_args()
    doc=run()
    doc['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    target=Path(args.output);target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(doc,sort_keys=True,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'report':str(target),'status':doc['status'],
        'old_max_psd_dim':doc['inventory']['original_terminal_psd_dim'],
        'symmetry_reduced_max_psd_dim':doc['inventory']['largest_psd_dim_reduced_to'],
        'commutant_real_variables':doc['inventory']['covariant_terminal_hermitian_real_variables'],
        'reduction_percent':doc['inventory']['real_variable_reduction_percent'],
        'numerical_checks':{'noisy_channel_error':doc['diagnostics']['noisy_channel_covariance_error'],
            'switch_error':doc['diagnostics']['switch_target_covariance_error'],
            'link_error':doc['diagnostics']['one_slot_link_covariance_error'],
            'schur_n':[v['n_spins'] for v in doc['diagnostics']['schur_small_reference']]},
        'solver_executed':False,'qcs01_status':'UNKNOWN'},indent=2))

if __name__=='__main__':main()
