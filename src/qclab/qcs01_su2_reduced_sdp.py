"""Small one-slot SU2-reduced-vs-unrestricted CPTP-comb primal SDP calibration.

The objective is synthetic and SU2-invariant, not the quantum switch.  The
purpose is to test that the exact symmetry restriction preserves optimum,
causal equalities and positivity for a known feasible problem.  Full 4-slot
QCS-01 optimization is NOT implemented or called.
"""
from __future__ import annotations
import importlib.util
import resource
import sys
import time
import tracemalloc
import numpy as np
from .qcs01_su2_reduced import (_dense_intertwiners,inventory,lift_small,
    extract_small,uniform_fo_blocks,reduced_pairing)
from .qcs01_fo4_terminal_elimination import FOLayout,equality_residuals

SCOPE='ONE_SLOT_CT_SYNTHETIC_SU2_INVARIANT_LINEAR_OBJECTIVE_FULL_VS_REDUCED; NOT_QCS01'
SCHEMA='QCL-S4-12-ONE-SLOT-SU2-CONIC-CALIBRATION-1'
TOL=2e-6


def synthetic_invariant_objective(seed=412):
    rng=np.random.default_rng(seed)
    blocks={}
    for info in inventory(1)['sectors']:
        d=info['psd_block_dim']; a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        blocks[info['spin']]=(a+a.conj().T)/2
    h=lift_small(1,blocks)
    return h/max(abs(np.linalg.eigvalsh(h)))


def _validated_witness(w,objective,*,tol=TOL):
    if w is None or np.asarray(w).shape!=(64,64):
        raise ValueError('Missing/wrong one-slot CT witness')
    w=np.asarray(w,complex)
    if not np.isfinite(w).all():raise ValueError('Nonfinite witness')
    caus=equality_residuals(w,FOLayout(n_slots=1,d_p=4,d_f=4),tol=tol)
    value=float(np.trace(objective@w).real)
    caus['objective']=value
    if not caus['valid_numeric']:raise ValueError('Invalid physical causal witness '+str(caus))
    return caus


def _rss_mib():
    val=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return val/(1024**2) if sys.platform=='darwin' else val/1024


def _complex_json(a):
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def _restore(a):
    return np.asarray(a['real'],dtype=float)+1j*np.asarray(a['imag'],dtype=float)


def run(*,solver='CLARABEL',dry_run=False):
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY missing; pip install -e ".[sdp]"')
    import cvxpy as cp
    if solver not in cp.installed_solvers():
        raise RuntimeError('Missing SDP solver '+solver)
    H=synthetic_invariant_objective()
    e=_dense_intertwiners(1)
    full=cp.Variable((64,64),hermitian=True)
    sectors={info['spin']:cp.Variable((info['psd_block_dim'],)*2,hermitian=True)
             for info in inventory(1)['sectors']}
    reduced=sum((e[j]@cp.kron(sectors[j],np.eye(2*j+1))@e[j].conj().T for j in sectors))

    def conic_recurrence(w):
        # Tr_F W = W1 ⊗ I_{O1}, and Tr_{I1} W1 = I_P.
        trace_f=cp.partial_trace(w,[4,2,2,4],axis=3)
        w1=cp.partial_trace(trace_f,[4,2,2],axis=2)/2
        return [trace_f==cp.kron(w1,np.eye(2)),
                cp.partial_trace(w1,[4,2],axis=1)==np.eye(4)]

    models={
       'unrestricted':cp.Problem(cp.Maximize(cp.real(cp.trace(H@full))),
                       [full>>0]+conic_recurrence(full)),
       'covariant':cp.Problem(cp.Maximize(cp.real(cp.trace(H@reduced))),
                      [x>>0 for x in sectors.values()]+conic_recurrence(reduced))
    }
    begin=time.perf_counter();rss_before=_rss_mib();tracemalloc.start()
    canonical={key:list(p.get_problem_data(solver)[0]['A'].shape) for key,p in models.items()}
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    timings={'canonicalization_seconds_both':time.perf_counter()-begin,
             'canonical_A_shapes':canonical,'tracemalloc_peak_canonicalization_bytes':peak,
             'peak_process_rss_mib_before':rss_before,
             'peak_process_rss_mib_after_canonicalization':_rss_mib()}
    base={'schema_version':SCHEMA,'scope':SCOPE,'solver':solver,'solver_metrics':timings,
          'synthetic_objective_seed':412,'full_4slot_solver_executed':False,
          'qcs01_status':'UNKNOWN','comparison':'ONE_SLOT_CT_GENERAL_VS_SU2_COMMUTANT'}
    if dry_run:
        return {**base,'solver_executed':False,'status':'CANONICALIZED_ONLY_NO_SOLVE'}
    for key,model in models.items():
        model.solve(solver=solver,verbose=False)
        timings[key+'_status']=model.status
        timings[key+'_solve_seconds']=model.solver_stats.solve_time
        if model.status not in ('optimal','optimal_inaccurate'):
            raise RuntimeError(f'{key} conic solver returned {model.status}')
    Wfull=full.value
    if Wfull is None or any(sectors[j].value is None for j in sectors):
        raise RuntimeError('Missing conic witnesses')
    X={j:sectors[j].value for j in sectors}
    Wreduced=lift_small(1,X)
    residual_full=_validated_witness(Wfull,H)
    residual_reduced=_validated_witness(Wreduced,H)
    min_block={str(j):float(np.linalg.eigvalsh((Xj+Xj.conj().T)/2)[0]) for j,Xj in X.items()}
    if min(min_block.values()) < -TOL:raise RuntimeError('Non-PSD covariant block')
    delta=abs(residual_full['objective']-residual_reduced['objective'])
    if delta>2e-5:raise RuntimeError('Unrestricted and covariant SDP objective mismatch')
    Wtwirled=lift_small(1,extract_small(1,Wfull))
    residual_twirled=_validated_witness(Wtwirled,H)
    if abs(residual_twirled['objective']-residual_full['objective'])>2e-5:
        raise RuntimeError('Twirling changed invariant objective')
    timings['peak_process_rss_mib_after_solver']=_rss_mib()
    inaccurate=any(m.status=='optimal_inaccurate' for m in models.values())
    return {**base,'solver_executed':True,
            'status':'NUMERIC_VALIDATED_CONIC_INACCURATE; NOT_QCS01' if inaccurate
                     else 'NUMERIC_VALIDATED_CONIC; NOT_QCS01',
            'verification':{'valid_numeric':True,'tolerance':TOL,
                            'unrestricted':residual_full,'covariant':residual_reduced,
                            'twirled_unrestricted':residual_twirled,
                            'min_covariant_psd_block_eigenvalues':min_block,
                            'absolute_primal_optimum_gap':delta,
                            'verifier_solver_calls':0},
            'witnesses':{'unrestricted':_complex_json(Wfull),
                         'covariant_blocks':{str(j):_complex_json(X[j]) for j in X}}}


def verify_serialized(report):
    if report.get('schema_version')!=SCHEMA or report.get('scope')!=SCOPE:
        raise ValueError('Unexpected scientific schema/scope')
    if report.get('synthetic_objective_seed')!=412 or report.get('full_4slot_solver_executed') is not False or report.get('qcs01_status')!='UNKNOWN':
        raise ValueError('Incorrect QCS01 scope')
    if not report.get('solver_executed'):
        if report.get('status')!='CANONICALIZED_ONLY_NO_SOLVE' or 'witnesses' in report:
            raise ValueError('Malformed canonicalization-only report')
        return {'capacity_only':True,'solver_calls':0,'qcs01_status':'UNKNOWN'}
    metrics=report.get('solver_metrics',{})
    st=[metrics.get(n+'_status') for n in ('unrestricted','covariant')]
    if any(x not in ('optimal','optimal_inaccurate') for x in st):
        raise ValueError('Unsupported solver status')
    expected='NUMERIC_VALIDATED_CONIC_INACCURATE; NOT_QCS01' if 'optimal_inaccurate' in st else 'NUMERIC_VALIDATED_CONIC; NOT_QCS01'
    if report.get('status')!=expected:raise ValueError('Inconsistent accuracy provenance')
    H=synthetic_invariant_objective()
    witness=report.get('witnesses',{})
    try:
        full=_restore(witness['unrestricted'])
        bs={int(j):_restore(x) for j,x in witness['covariant_blocks'].items()}
        from .qcs01_su2_reduced import _blocks
        _blocks(1,bs,hermitian=True)
        free=_validated_witness(full,H)
        reduced=_validated_witness(lift_small(1,bs),H)
        twirled=_validated_witness(lift_small(1,extract_small(1,full)),H)
    except (KeyError,TypeError,ValueError) as e:
        raise ValueError('Invalid serialized witness: '+str(e)) from e
    delta=abs(free['objective']-reduced['objective'])
    if delta>2e-5 or abs(twirled['objective']-free['objective'])>2e-5:
        raise ValueError('No valid SU2 comparison of optima')
    stated=report.get('verification',{})
    if stated.get('valid_numeric') is not True or not np.isfinite(stated.get('absolute_primal_optimum_gap',float('nan'))):
        raise ValueError('No numeric verification')
    for key,value in (('unrestricted',free),('covariant',reduced),('twirled_unrestricted',twirled)):
        declared=stated.get(key,{})
        if declared.get('valid_numeric') is not True:
            raise ValueError('Claimed failed witness')
        for metric in ('objective','max_causal_frobenius_residual','min_terminal_psd_eigenvalue'):
            claimed=float(declared.get(metric,float('nan')))
            if not np.isfinite(claimed) or abs(claimed-value[metric])>1e-9:
                raise ValueError('Tampered numerical witness metric')
    if abs(float(stated['absolute_primal_optimum_gap'])-delta)>1e-9:
        raise ValueError('Tampered optimum comparison')
    return {'valid_numeric':True,'one_slot_full_vs_covariant_objective_abs_gap':delta,
            'unrestricted_optimum':free['objective'],'covariant_optimum':reduced['objective'],
            'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
