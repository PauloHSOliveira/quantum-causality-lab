#!/usr/bin/env python3
"""Independent solver-free verification of structured FO4 circuit and adjoint evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_fo4_structured_link import (
    SCHEMA,SCOPE,ORDERS,control_bypass_circuit,channeled_choi_unitary,
    forward_repeated,slot_chois_for_order,adjoint,independent_control_target_serial_unitary,
)
from qclab.qcs01_fo4_preflight import validated_basis_manifest
from run_qcs01_fo4_structured_link import SOURCES


def verify(report_path):
    doc=json.loads(Path(report_path).read_text())
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Scientific scope or schema mismatch')
    if set(doc.get('source_sha256',{}))!=set(SOURCES):
        raise ValueError('Missing / extra SHA-256 sources')
    for name in SOURCES:
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=doc['source_sha256'][name]:
            raise ValueError('SHA-256 source mismatch: '+name)
    if doc.get('status')!='STRUCTURED_CIRCUIT_AND_LAZY_ADJOINT_NUMERIC_CHECKED; NO_SDP' or doc.get('conventions_id')!='QCL-MATH-001/v0.2.1':
        raise ValueError('Invalid scientific status or conventions')
    if doc.get('full_four_slot_fo_cone_parameterized') is not False or doc.get('full_4096_terminal_matrix_materialized') is not False:
        raise ValueError('Incorrect full FO cone / dense matrix provenance')
    if doc.get('solver_executed') is not False or doc.get('canonicalization_executed') is not False:
        raise ValueError('This runner cannot claim solver or canonicalization execution')
    if any(doc.get(name)!='UNKNOWN' for name in ('fo_feasibility','mix_feasibility','qc_cc_feasibility','qcs01_status')):
        raise ValueError('Unsupported QCS-01 feasibility conclusion')
    if doc.get('basis_samples_evaluated')!=0 or doc.get('all_six_orders_evaluated') is not True:
        raise ValueError('Invalid basis/evaluated-orders scope')
    if doc.get('basis_reference')!=validated_basis_manifest(ROOT/'evidence/basis-35-manifest.json'):
        raise ValueError('Frozen basis manifest changed')
    if doc.get('model')!='FIXED_ORDER_FO4_RESTRICTED_MEMORY_QUBIT_CPTP_CIRCUIT_ONLY':
        raise ValueError('Unexpected process family')
    rows=doc.get('probe_results')
    if not isinstance(rows,list) or [x.get('type_order') for x in rows]!=list(ORDERS):
        raise ValueError('Missing or repeated physical FO order')
    circuit=control_bypass_circuit()
    H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
    S=np.diag([1,1j]).astype(complex)
    a=channeled_choi_unitary(H);b=channeled_choi_unitary(S)
    maxf=0.;maxa=0.
    for index,row in enumerate(rows):
        order=ORDERS[index]
        if row.get('physically_coherent_control_bypassed') is not True or row.get('ct_chosen_probe')!='A=Hadamard,B=phase_S; two copies each':
            raise ValueError('Incorrect physical probe provenance')
        out,meta=forward_repeated(circuit,order,a,b)
        ref=independent_control_target_serial_unitary([H if x=='A' else S for x in order])
        err=float(np.linalg.norm(out-ref,'fro'))
        tr=float(np.linalg.norm(np.einsum('iojo->ij',out.reshape(4,4,4,4))-np.eye(4),'fro'))
        rng=np.random.default_rng(1000+index)
        y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
        overlap,dual_meta=adjoint(slot_chois_for_order(order,a,b),y).overlap_with_circuit(circuit)
        ae=float(abs(np.vdot(out,y)-overlap))
        maxf=max(maxf,err);maxa=max(maxa,ae)
        for name,value in [('independent_control_target_frobenius_error',err),
                           ('trace_preserving_frobenius_error',tr),
                           ('complex_hs_adjoint_absolute_error',ae)]:
            reported=row.get(name)
            if type(reported) not in (float,int) or not np.isfinite(reported) or abs(reported-value)>1e-10 or value>1e-10:
                raise ValueError('Invalid / tampered reported test result: '+name)
        if row.get('forward_contraction')!=meta or row.get('adjoint_contraction')!=dual_meta:
            raise ValueError('Unmatched tensor contraction size/path metadata')
    return {'valid_numeric_structured_link':True,'orders_checked':6,
            'max_forward_error':maxf,'max_adjoint_error':maxa,
            'full_terminal_dense_matrix_allocated':False,
            'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/qcs01-fo4-structured-link-local.json')
    args=p.parse_args()
    print(json.dumps(verify(args.report),indent=2))
