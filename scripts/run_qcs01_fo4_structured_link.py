#!/usr/bin/env python3
"""Safe QCS-01 structured FO4 circuit/adjoint diagnostic; NEVER invokes SDP."""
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
from qclab.qcs01_fo4_structured_link import (
    SCHEMA,SCOPE,CONVENTIONS_ID,ORDERS,control_bypass_circuit,
    channeled_choi_unitary,forward_repeated,forward,slot_chois_for_order,
    adjoint,independent_control_target_serial_unitary,
)
from qclab.qcs01_fo4_preflight import validated_basis_manifest

SOURCES=('src/qclab/qcs01_fo4_structured_link.py',
         'scripts/run_qcs01_fo4_structured_link.py',
         'scripts/verify_qcs01_fo4_structured_link.py',
         'tests/test_qcs01_fo4_structured_link.py')


def rss_mib():
    value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value/(1024**2) if sys.platform=='darwin' else value/1024


def run(max_intermediate_elements=65536):
    basis=validated_basis_manifest(ROOT/'evidence/basis-35-manifest.json')
    if basis['test_pairs']!=1225:
        raise AssertionError('Unexpected frozen basis cardinality')
    circuit=control_bypass_circuit()
    H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
    S=np.diag([1,1j]).astype(complex)
    a=channeled_choi_unitary(H);b=channeled_choi_unitary(S)
    t0=time.perf_counter();before=rss_mib();tracemalloc.start()
    probes=[]
    for index,order in enumerate(ORDERS):
        actual,meta=forward_repeated(circuit,order,a,b,max_intermediate_elements=max_intermediate_elements)
        independent=independent_control_target_serial_unitary([H if t=='A' else S for t in order])
        physical_error=float(np.linalg.norm(actual-independent,'fro'))
        trace_error=float(np.linalg.norm(np.einsum('iojo->ij',actual.reshape(4,4,4,4))-np.eye(4),'fro'))
        rng=np.random.default_rng(1000+index)
        Y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
        kernel=adjoint(slot_chois_for_order(order,a,b),Y)
        overlap,adjoint_meta=kernel.overlap_with_circuit(circuit,max_intermediate_elements=max_intermediate_elements)
        adjoint_error=float(abs(np.vdot(actual,Y)-overlap))
        if (physical_error>1e-10 or trace_error>1e-10 or adjoint_error>1e-10):
            raise RuntimeError(f'FO4 memory circuit / adjoint check failed for {order}')
        probes.append({'type_order':order,'physically_coherent_control_bypassed':True,
                       'ct_chosen_probe':'A=Hadamard,B=phase_S; two copies each',
                       'independent_control_target_frobenius_error':physical_error,
                       'trace_preserving_frobenius_error':trace_error,
                       'complex_hs_adjoint_absolute_error':adjoint_error,
                       'forward_contraction':meta,'adjoint_contraction':adjoint_meta})
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    report={'schema_version':SCHEMA,'scope':SCOPE,'conventions_id':CONVENTIONS_ID,
            'status':'STRUCTURED_CIRCUIT_AND_LAZY_ADJOINT_NUMERIC_CHECKED; NO_SDP',
            'model':'FIXED_ORDER_FO4_RESTRICTED_MEMORY_QUBIT_CPTP_CIRCUIT_ONLY',
            'full_four_slot_fo_cone_parameterized':False,
            'full_4096_terminal_matrix_materialized':False,
            'basis_reference':basis,
            'basis_samples_evaluated':0,
            'all_six_orders_evaluated':True,
            'probe_results':probes,
            'memory':{'peak_process_rss_mib_before':before,
                      'peak_process_rss_mib_after':rss_mib(),
                      'python_tracemalloc_peak_bytes':peak,
                      'wall_seconds_all_six_orders':time.perf_counter()-t0,
                      'rss_warning':'ru_maxrss is cumulative; tracemalloc omits native allocations'},
            'solver_executed':False,'canonicalization_executed':False,
            'fo_feasibility':'UNKNOWN','mix_feasibility':'UNKNOWN',
            'qc_cc_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
    return report


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--max-intermediate-elements',type=int,default=65536)
    p.add_argument('--output',default='evidence/qcs01-fo4-structured-link-local.json')
    args=p.parse_args()
    report=run(args.max_intermediate_elements)
    report['source_sha256']={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                              for name in SOURCES}
    path=Path(args.output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'report':str(path),'status':report['status'],
                      'orders':[row['type_order'] for row in report['probe_results']],
                      'max_forward_error':max(x['independent_control_target_frobenius_error'] for x in report['probe_results']),
                      'max_adjoint_error':max(x['complex_hs_adjoint_absolute_error'] for x in report['probe_results']),
                      'memory':report['memory'],'solver_executed':False,
                      'qcs01_status':report['qcs01_status']},indent=2))

if __name__=='__main__':main()
