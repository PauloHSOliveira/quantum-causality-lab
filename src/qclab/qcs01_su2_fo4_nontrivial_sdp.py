"""Nonconstant SU(2)-invariant control-phase objective: FO1/FO2 conic test.

Includes explicit *optional* FO4 canonicalization entrypoint for execution in
an independently RSS-monitored child, NEVER a FO4 solve. The default for
n_slots=4 is a symbolic capacity audit, with no import of CVXPY.

NO simulation of the quantum switch is attempted; QCS-01 remains UNKNOWN.
"""
from __future__ import annotations
import importlib.util
import resource
import sys
import time
import tracemalloc
import numpy as np
from .qcs01_su2_fo4_causal import causal_rhs,causal_residuals,paths
from .qcs01_su2_fo4_sparse_sdp import cvx_causal_map,sparse_inventory
from .qcs01_su2_fo4_objective import (
    SCHEMA as OBJECTIVE_SCHEMA, ANALYTIC_OPTIMUM,calibration_components,
    control_phase_witness,check_calibration,
)
from .qcs01_su2_reduced import link_forward

SCHEMA='QCL-S4-14-SU2-NONTRIVIAL-CONIC-1'
SCOPE='NONCONSTANT_SU2_CONTROL_PHASE_OBJECTIVE_SMALL_CONIC_AND_FO4_SAFE_CAPACITY; NOT_QCS01'
TOL=1e-5


def _rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


def no_fo4_solver_capacity():
    capacity=sparse_inventory(4)
    return {
        'schema_version':SCHEMA,'scope':SCOPE,
        'status':'FO4_CAPACITY_ONLY_CANONICALIZATION_NOT_ATTEMPTED',
        'n_slots':4,'solver_executed':False,'canonicalization_executed':False,
        'four_slot_solver_integrated':False,
        'linear_maps_validated_in_sprint_4_13':True,
        'target_analytic_optimum':ANALYTIC_OPTIMUM,
        'objective_is_nonconstant_on_feasible_fo':True,
        'sparse_inventory':capacity,
        'qcs01_status':'UNKNOWN',
    }


def _ensure_cvx(solver):
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY unavailable: execute the conic test in the Mac venv')
    import cvxpy as cp
    if solver not in cp.installed_solvers():
        raise RuntimeError(f'{solver} not an installed conic solver')
    return cp


def _cvx_causal_map_fo4(term):
    """Assemble complete five-stage FO4 equations using sparse Schur maps.

    Deliberately bypasses S4.13's *small-calibration-only* cvx_causal_map
    gate. Call this only inside externally monitored canonicalization child.
    """
    from .qcs01_su2_fo4_sparse_sdp import _cvx_apply,_cvx_add
    n_slots=4
    total=2*n_slots+2
    tail=_cvx_apply(term,total,2,'trace_last',True)
    r={n_slots:{j:x/2 for j,x in _cvx_apply(tail,total-1,1,'trace_last').items()}}
    for k in range(n_slots,1,-1):
        first=_cvx_apply(r[k],2*k,1,'trace_last')
        r[k-1]={j:x/2 for j,x in _cvx_apply(first,2*k-1,1,'trace_last').items()}
    outputs=[_cvx_apply(r[1],2,1,'trace_last')]
    for k in range(2,n_slots+1):
        outputs.append(_cvx_add(_cvx_apply(r[k],2*k,1,'trace_last'),
                                _cvx_apply(r[k-1],2*k-2,1,'append_identity')))
    outputs.append(_cvx_add(tail,_cvx_apply(r[n_slots],2*n_slots,1,'append_identity')))
    return tuple(outputs)


def make_model(n_slots,*,solver='CLARABEL',allow_fo4_worker=False):
    """Construct nonconstant FO calibration SDP; 4 only for guarded worker.

    Physical FO4 variables: six independent Hermitian PSD blocks, causal
    stages A_red(W)=b, objective <H_Z,W> linear and invariant. The Mac
    runner does NOT permit calling `solve` on the FO4 model.
    """
    if n_slots not in (1,2,4):raise ValueError('Only 1,2,4 slots supported')
    if n_slots==4 and not allow_fo4_worker:
        raise MemoryError('Full FO4 canonicalization requires explicit guarded process opt-in')
    cp=_ensure_cvx(solver)
    H=calibration_components(n_slots)[1]
    var={2*j:cp.Variable(x.shape,hermitian=True,name=f'FO{n_slots}_j2_{2*j}')
         for j,x in H.items()}
    if n_slots==4:
        eq=_cvx_causal_map_fo4(var)
    else:
        eq=cvx_causal_map(var,n_slots)
    b=causal_rhs(n_slots=n_slots)
    constraints=[x >> 0 for x in var.values()]
    for stage,rhs in zip(eq,b):
        for j in stage:
            constraints.append(stage[j] == rhs[j])
    target=cp.real(sum(cp.trace(H[j//2].conj().T@x) for j,x in var.items()))
    return cp.Problem(cp.Maximize(target),constraints),var,H


def run_small_conic(*,n_slots=2,solver='CLARABEL',dry_run=False):
    if n_slots==4:
        if not dry_run:raise MemoryError('Full FO4 solve forbidden; use optional separate canonicalization probe')
        return no_fo4_solver_capacity()
    if n_slots not in (1,2):raise ValueError('Small conic n_slots=1/2 only')
    source=check_calibration(n_slots)
    model,vars_,H=make_model(n_slots,solver=solver)
    rss_before=_rss_mib();t0=time.perf_counter();tracemalloc.start()
    data=model.get_problem_data(solver)[0]
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    metrics={
        'canonical_A_shape':list(data['A'].shape),
        'canonical_A_nonzeros':int(data['A'].nnz),
        'canonicalization_seconds':time.perf_counter()-t0,
        'tracemalloc_peak_canonicalization_bytes':int(peak),
        'rss_highwater_mib_before':rss_before,
        'rss_highwater_mib_after_canonicalization':_rss_mib(),
        'rss_is_cumulative':True,
    }
    report={
        'schema_version':SCHEMA,'scope':SCOPE,'n_slots':n_slots,
        'solver':solver,'model':'PHYSICAL_CT_FO_SU2_INVARIANT_Z_CONTROL_TARGET',
        'target_analytic_optimum':ANALYTIC_OPTIMUM,
        'objective_is_nonconstant_on_feasible_fo':True,
        'source_witness_objectives':{
            'phase_gate':source['phase_witness_objective'],
            'identity_control':source['identity_witness_objective'],
        },
        'objective_upper_bound_argument':source['upper_bound_argument'],
        'solver_metrics':metrics,'four_slot_solver_integrated':False,
        'qcs01_status':'UNKNOWN',
    }
    if dry_run:
        return {**report,'status':'SMALL_CANONICALIZED_ONLY_NO_SOLVE',
                'solver_executed':False,'canonicalization_executed':True}
    model.solve(solver=solver,verbose=False)
    metrics['solver_status']=str(model.status)
    metrics['solver_seconds']=model.solver_stats.solve_time
    metrics['rss_highwater_mib_after_solve']=_rss_mib()
    if model.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError('Unacceptable solver status: '+str(model.status))
    if any(x.value is None for x in vars_.values()):raise RuntimeError('Missing solver blocks')
    blocks={j:np.asarray(x.value,complex) for j,x in vars_.items()}
    witness_report=causal_residuals(blocks,n_slots=n_slots,tol=TOL)
    objective=float(sum(np.vdot(H[j//2],x).real for j,x in blocks.items()))
    if not witness_report['valid_numeric'] or abs(objective-16)>2e-4:
        raise RuntimeError('Invalid conic witness or objective')
    return {**report,'status':('NUMERIC_CALIBRATED_OPTIMAL_INACCURATE' if model.status=='optimal_inaccurate'
                              else 'NUMERIC_CALIBRATED_OPTIMAL'),
            'solver_executed':True,'canonicalization_executed':True,
            'verification':{
                'valid_numeric':True,'objective':objective,
                'absolute_gap_to_analytic_upper_bound':abs(objective-ANALYTIC_OPTIMUM),
                'causal':witness_report,'numerical_only':True,
            },
            'witness':{str(j):{'real':x.real.tolist(),'imag':x.imag.tolist()}
                       for j,x in blocks.items()}}


def verify_report(r):
    """Independent no-solver witness checks and forbidden-claim rejection."""
    if r.get('schema_version')!=SCHEMA or r.get('scope')!=SCOPE or r.get('qcs01_status')!='UNKNOWN':
        raise ValueError('Scientific schema/scope/status mismatch')
    if r.get('four_slot_solver_integrated') is not False:
        raise ValueError('Unsupported FO4 solver claim')
    if r.get('n_slots')==4:
        expected=no_fo4_solver_capacity()
        if r!=expected:raise ValueError('Tampered four-slot capacity-only report')
        return {'valid_symbolic_fo4_capacity':True,'canonicalization_calls':0,
                'solver_calls':0,'qcs01_status':'UNKNOWN'}
    n=r.get('n_slots')
    if n not in (1,2):raise ValueError('Unsupported calibration size')
    reference=check_calibration(n)
    if r.get('target_analytic_optimum')!=16 or r.get('objective_is_nonconstant_on_feasible_fo') is not True:
        raise ValueError('False objective description')
    refs=r.get('source_witness_objectives',{})
    if abs(refs.get('phase_gate',float('inf'))-reference['phase_witness_objective'])>1e-8 or abs(refs.get('identity_control',float('inf'))-reference['identity_witness_objective'])>1e-8:
        raise ValueError('Known physical witness objectives forged')
    if r.get('status')=='SMALL_CANONICALIZED_ONLY_NO_SOLVE':
        if r.get('solver_executed') is not False or r.get('canonicalization_executed') is not True or 'witness' in r:
            raise ValueError('Invalid canonicalization-only claim')
        return {'valid_small_canonicalization_report':True,'solver_calls':0,'qcs01_status':'UNKNOWN'}
    if r.get('solver_executed') is not True or r.get('canonicalization_executed') is not True:
        raise ValueError('Nonexistent solver result')
    status=r.get('solver_metrics',{}).get('solver_status')
    expected='NUMERIC_CALIBRATED_OPTIMAL' if status=='optimal' else 'NUMERIC_CALIBRATED_OPTIMAL_INACCURATE'
    if status not in ('optimal','optimal_inaccurate') or r.get('status')!=expected:
        raise ValueError('Conic status mismatched')
    expected_keys=set(2*j for j in calibration_components(n)[1])
    try:
        matrices={int(j):np.asarray(val['real'],float)+1j*np.asarray(val['imag'],float)
                  for j,val in r['witness'].items()}
        if set(matrices)!=expected_keys:raise ValueError('Missing / unexpected spin blocks')
        causal=causal_residuals(matrices,n_slots=n,tol=TOL)
        H=calibration_components(n)[1]
        objective=float(sum(np.vdot(H[j//2],x).real for j,x in matrices.items()))
    except (KeyError,TypeError,ValueError) as e:
        raise ValueError('Invalid conic witness data') from e
    if not causal['valid_numeric'] or abs(objective-16)>2e-4:
        raise ValueError('Conic witness fails independent validation')
    checked=r.get('verification',{})
    if checked.get('valid_numeric') is not True or checked.get('numerical_only') is not True:
        raise ValueError('Invalid numerical-only provenance')
    if not np.isfinite(checked.get('objective',float('nan'))) or abs(checked['objective']-objective)>1e-8:
        raise ValueError('Tampered objective')
    reported_gap=checked.get('absolute_gap_to_analytic_upper_bound',float('nan'))
    if not isinstance(reported_gap,(int,float)) or not np.isfinite(reported_gap) or abs(reported_gap-abs(16-objective))>1e-8:
        raise ValueError('Tampered bound gap')
    reported_causal=checked.get('causal',{}).get('max_causal_block_frobenius_residual',float('nan'))
    if not isinstance(reported_causal,(int,float)) or not np.isfinite(reported_causal) or abs(reported_causal-causal['max_causal_block_frobenius_residual'])>1e-8:
        raise ValueError('Tampered causal residual')
    return {'valid_numeric_nonconstant_conic':True,'n_slots':n,
            'objective':objective,'analytic_optimum':16.,
            'solver_calls_in_verifier':0,'qcs01_status':'UNKNOWN'}
