#!/usr/bin/env python3
"""Verify FO4 SCS-indirect guarded calibration output WITHOUT invoking CVXPY / the solver.

Requires both JSON and its checksum-bound NPZ witness for positive claims.
This is a numerical, tolerance-bounded check, NOT a rigorous dual proof.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_causal import causal_residuals
from qclab.qcs01_su2_fo4_objective import calibration_components
from run_qcs01_fo4_guarded_scs import (
    SCHEMA,SCOPE,SOURCE_FILES,EXPECTED_PSD_BLOCKS,EXPECTED_A_SHAPE,
    EXPECTED_A_NNZ,CALIBRATION_BOUND,
)

STATUS_NON_SOLVE={
    'FO4_SOLVE_NOT_AUTHORIZED',
    'INSUFFICIENT_AVAILABLE_RAM_FOR_CONFIGURED_WATCHDOG',
    'ANOTHER_FO4_SOLVER_RUNNING',
}
STATUS_FAILED={
    'RSS_WATCHDOG_TERMINATED','WALL_WATCHDOG_TERMINATED',
    'FO4_SOLVER_WORKER_FAILED', 'SOLVER_UNRESOLVED','NUMERIC_WITNESS_INVALID',
}
STATUS_VALID={
    'NUMERIC_VALIDATED_OPTIMAL','NUMERIC_VALIDATED_OPTIMAL_INACCURATE',
}


def _numeric_equal(a,b,tol=1e-8):
    return isinstance(a,(float,int)) and not isinstance(a,bool) and np.isfinite(a) and abs(a-b)<=tol


def verify(path):
    path=Path(path).resolve()
    report=json.loads(path.read_text())
    if (report.get('schema_version')!=SCHEMA or report.get('scope')!=SCOPE or
        report.get('qcs01_status')!='UNKNOWN' or report.get('model')!=
        'SU2_INVARIANT_Z_CONTROL_CALIBRATION_ALL_FOUR_SLOTS_IDENTITY'):
        raise ValueError('Scientific schema/model/status mismatch')
    if report.get('psd_block_dims')!=list(EXPECTED_PSD_BLOCKS) or not _numeric_equal(report.get('analytic_objective_bound'),CALIBRATION_BOUND):
        raise ValueError('Incorrect FO4 physical sector inventory')
    if report.get('watchdog_not_hard_memory_limit') is not True:
        raise ValueError('Watchdog guarantee overstated')
    source=report.get('source_sha256')
    if not isinstance(source,dict) or set(source)!=set(SOURCE_FILES):
        raise ValueError('Missing or extra source hashes')
    for filename in SOURCE_FILES:
        actual=hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()
        if source.get(filename)!=actual:
            raise ValueError('Source SHA-256 mismatch: '+filename)
    if report.get('solver_backend')!='SCS':
        raise ValueError('Unexpected solver backend')
    settings=report.get('solver_settings', {})
    if (settings.get('use_indirect') is not True or
        settings.get('normalize') is not True or
        not isinstance(settings.get('max_iters'),int) or
        not 10<=settings['max_iters']<=50000):
        raise ValueError('Invalid SCS solver settings')
    status=report.get('status')
    if status in STATUS_NON_SOLVE:
        if report.get('worker_spawned') is not False or report.get('solver_executed') is not False or report.get('canonicalization_executed') is not False:
            raise ValueError('False no-solver claim')
        if 'witness_file' in report:raise ValueError('Unexpected witness')
        if status=='FO4_SOLVE_NOT_AUTHORIZED':
            capacity=report.get('safe_capacity',{})
            if capacity.get('solver_executed') is not False or capacity.get('qcs01_status')!='UNKNOWN':
                raise ValueError('Invalid safe-capacity report')
        return {'valid_provenance':True,'status':status,'solver_executed':False,
                'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
    if status not in STATUS_FAILED|STATUS_VALID:
        raise ValueError('Unknown guarded result status')
    if report.get('worker_spawned') is not True:
        raise ValueError('Missing worker provenance')
    monitor=report.get('monitor',{})
    for field in ('peak_sampled_worker_rss_mib','wall_seconds_total'):
        if not _numeric_equal(monitor.get(field),monitor.get(field),tol=0):
            raise ValueError('Malformed worker metrics')
        if monitor[field]<0:raise ValueError('Negative worker metrics')
    if not isinstance(monitor.get('samples'),int) or monitor['samples']<1:
        raise ValueError('Missing RSS samples')
    if monitor.get('rss_watchdog_not_hard_limit') is not True:
        raise ValueError('False watchdog claim')
    checkpoint=report.get('worker_checkpoint',{})
    if not isinstance(checkpoint,dict) or not isinstance(checkpoint.get('stage'),str):
        raise ValueError('Missing worker checkpoint')
    if status in STATUS_FAILED:
        if 'witness_file' in report:raise ValueError('Unexpected failed-solve witness')
        if status in ('RSS_WATCHDOG_TERMINATED','WALL_WATCHDOG_TERMINATED'):
            if report.get('solver_executed') is not False or monitor.get('termination_reason')!=status:
                raise ValueError('Watchdog status mismatch')
        if status=='FO4_SOLVER_WORKER_FAILED' and report.get('solver_executed') is not False:
            raise ValueError('Incorrect worker failure provenance')
        if status in ('SOLVER_UNRESOLVED','NUMERIC_WITNESS_INVALID'):
            if report.get('solver_executed') is not True or report.get('worker_report',{}).get('worker_status')!=status:
                raise ValueError('Missing unresolved solver provenance')
        return {'valid_provenance':True,'status':status,
                'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
    if report.get('solver_executed') is not True or report.get('canonicalization_executed') is not True:
        raise ValueError('Solution without solver/canonicalization')
    payload=report.get('worker_report',{})
    if payload.get('worker_status')!=status or payload.get('qcs01_status')!='UNKNOWN' or payload.get('solver_executed') is not True:
        raise ValueError('Unmatched solver worker report')
    metrics=payload.get('metrics',{})
    if metrics.get('canonical_A_shape')!=list(EXPECTED_A_SHAPE) or metrics.get('canonical_A_nonzeros')!=EXPECTED_A_NNZ:
        raise ValueError('Unexpected canonical conic problem')
    if metrics.get('solver')!='SCS' or metrics.get('solver_settings')!=settings:
        raise ValueError('SCS solver identity/settings mismatch')
    expected_solver_status='optimal' if status=='NUMERIC_VALIDATED_OPTIMAL' else 'optimal_inaccurate'
    if metrics.get('solver_status')!=expected_solver_status or metrics.get('rigorous_dual_certificate') is not False:
        raise ValueError('Incorrect solver status or dual-certificate claim')
    if metrics.get('solver_dual_objective') is not None:
        raise ValueError('Unverified dual objective in report')
    filename=report.get('witness_file')
    if not isinstance(filename,str) or not filename.endswith('.witness.npz') or Path(filename).name!=filename:
        raise ValueError('Invalid witness reference path')
    witness_file=path.parent/filename
    if not witness_file.is_file() or witness_file.stat().st_size>20*1024*1024:
        raise ValueError('Missing or unexpectedly large NPZ witness')
    if hashlib.sha256(witness_file.read_bytes()).hexdigest()!=payload.get('witness_sha256'):
        raise ValueError('NPZ witness SHA256 mismatch')
    block_keys={f'j2_{j}' for j in range(0,11,2)}
    with np.load(witness_file,allow_pickle=False) as archive:
        if set(archive.files)!=block_keys:
            raise ValueError('Unexpected spin sectors in NPZ')
        matrices={j:np.asarray(archive[f'j2_{j}'],complex)
                  for j in range(0,11,2)}
    if [x.shape[0] for x in matrices.values()]!=list(EXPECTED_PSD_BLOCKS):
        raise ValueError('Unexpected witness block dimensions')
    for j,x in matrices.items():
        if x.shape!=(EXPECTED_PSD_BLOCKS[j//2],)*2 or not np.isfinite(x).all():
            raise ValueError('Nonfinite or malformed numerical witness')
    causal=causal_residuals(matrices,n_slots=4,tol=1e-5)
    H=calibration_components(4)[1]
    objective=float(sum(np.vdot(H[j//2],x).real for j,x in matrices.items()))
    if not causal['valid_numeric'] or abs(objective-CALIBRATION_BOUND)>2e-4:
        raise ValueError('Independent FO4 causal/PSD/objective validation failed')
    supplied=payload.get('verification',{})
    if (supplied.get('valid_numeric') is not True or supplied.get('numerical_not_rigorous') is not True or
        supplied.get('dual_certificate_present') is not False):
        raise ValueError('Non-rigorous numerical provenance not honored')
    for key,ref in [('objective',objective),('analytic_upper_bound',CALIBRATION_BOUND),
                    ('absolute_gap_to_analytic_bound',abs(CALIBRATION_BOUND-objective))]:
        if not _numeric_equal(supplied.get(key),ref):
            raise ValueError('Altered numerical objective: '+key)
    c=supplied.get('causal',{})
    for key in ('max_causal_block_frobenius_residual','min_psd_block_eigenvalue',
                'weighted_terminal_trace_real','max_hermiticity_residual'):
        if not _numeric_equal(c.get(key),causal[key]):
            raise ValueError('Altered causal/PSD metric: '+key)
    return {'valid_numeric_fo4_calibration':True,
        'status':status,'objective':objective,
        'absolute_gap_to_analytic_bound':abs(CALIBRATION_BOUND-objective),
        'max_causal_residual':causal['max_causal_block_frobenius_residual'],
        'min_psd_block_eigenvalue':causal['min_psd_block_eigenvalue'],
        'rigorous_dual_certificate':False,'verifier_solver_calls':0,
        'qcs01_status':'UNKNOWN'}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('report',nargs='?',default='evidence/colab-fo4-calibration-guarded.json')
    args=p.parse_args()
    print(json.dumps(verify(args.report),indent=2,allow_nan=False))
