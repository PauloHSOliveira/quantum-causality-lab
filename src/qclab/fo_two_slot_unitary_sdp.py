"""One binary, two-query non-replacement qubit unitary-channel comb SDP.

The unknown box is either Id or Rz(pi/3), reused identically in both slots.
This is a fixed-order two-slot causal comb, NOT QC-CC and NOT QCS-01.
The analytic optimum is (2+sqrt(3))/4, with independent Bures-angle bound.
"""
from __future__ import annotations

import importlib.util
import math
import resource
import sys
import time
import tracemalloc

import numpy as np

SCHEMA='QCL-S4-FO-TWO-SLOT-UNITARY-1'
SCOPE='TWO_SLOT_GENERAL_HERMITIAN_CAUSAL_COMB_BINARY_UNITARY_DISCRIMINATION; NOT_QCS01'
DIMS={'w':(32,32),'w2':(8,8),'w1':(2,2),
      'dual_x2':(16,16),'dual_x1':(4,4),'dual_z':(1,1)}
THETA=math.pi/3


def unitary_boxes():
    return (np.eye(2,dtype=complex),
            np.diag(np.exp(1j*np.array([-THETA/2,THETA/2]))))


def choi_unitary(u):
    """Unnormalized Choi, convention input⊗output; trace_output(J)=I."""
    vec=np.asarray(u,complex).T.reshape(-1)
    return np.outer(vec,vec.conj())


def objective():
    fproj=[np.diag([int(j==h) for j in range(2)]) for h in (0,1)]
    h=sum((.5*np.kron(np.kron(choi_unitary(u).T,choi_unitary(u).T),fproj[k])
           for k,u in enumerate(unitary_boxes())),np.zeros((32,32),complex))
    return (h+h.conj().T)/2


def _pt_last(a,dim=2):
    a=np.asarray(a,complex)
    n=a.shape[0]//dim
    return np.einsum('ikjk->ij',a.reshape(n,dim,n,dim),optimize=True)


def _effect(rho0,rho1):
    eig,vec=np.linalg.eigh((rho0-rho1 + (rho0-rho1).conj().T)/2)
    return vec[:,eig>1e-12]@vec[:,eig>1e-12].conj().T


def reference():
    """Analytic upper bound valid for arbitrary adaptive 2-query protocols.

    At each query, the Bures angle between hypotheses increases at most
    theta/2: all eigenvalues of the relative unitary lie on an arc of length
    theta<pi. By triangle inequality and data processing, after two queries
    the angle is <=theta. Fuchs-van de Graaf bounds trace distance by sin(theta).
    Applying U twice to |+> saturates this bound. A parallel Bell probe also
    saturates it, so there is NO demonstrated adaptive advantage here.
    """
    I,U=unitary_boxes()
    plus=np.array([1.,1.],complex)/np.sqrt(2)
    plus_rho=np.outer(plus,plus.conj())
    single0=plus_rho
    single1=U@plus_rho@U.conj().T
    seq1=U@single1@U.conj().T
    bell=np.array([1.,0.,0.,1.],complex)/np.sqrt(2)
    parallel0=np.outer(bell,bell.conj())
    pstate=np.kron(U,U)@bell
    parallel1=np.outer(pstate,pstate.conj())
    def success(a,b):
        return .5+.25*float(np.linalg.norm(a-b,ord='nuc'))
    exact=(2+math.sqrt(3))/4
    one=.5+.5*math.sin(THETA/2)
    two=success(single0,seq1)
    par=success(parallel0,parallel1)
    prod=.5+.5*math.sqrt(1-math.cos(THETA/2)**4)
    return {'hypotheses':['identity','Rz(pi/3)'],
            'relative_eigenphase_spread_radians':THETA,
            'single_query_optimum':one,
            'two_query_adaptive_upper_bound':exact,
            'sequential_two_query_success':two,
            'parallel_entangled_bell_success':par,
            'parallel_product_plus_probe_success':prod,
            'reference_formula':'(2+sqrt(3))/4',
            'upper_bound_method':'Bures angle/triangle inequality/data processing',
            'no_adaptive_advantage_claim':True}


def sequential_comb():
    """Causal comb achieving the optimum, using sequential unitary queries.

    Input I1 is |+>, O1 is wired coherently to I2, and O2 undergoes final
    Helstrom measurement. Uses the transposed POVM effect in Choi(O2,F).
    """
    I,U=unitary_boxes()
    plus=np.array([1.,1.],complex)/np.sqrt(2)
    start=np.outer(plus,plus.conj())
    psi1=U@U@plus
    target=np.outer(psi1,psi1.conj())
    m=_effect(start,target)
    post=np.kron(m.T,np.diag([1.,0.]))+np.kron((I-m).T,np.diag([0.,1.]))
    wire=choi_unitary(I)
    w1=start
    w2=np.kron(start,wire)
    w=np.kron(w2,post)
    return {'w':w,'w2':w2,'w1':w1,'effect':m}


def check_numeric(w,w2,w1,x2,x1,z,*,tol=2e-6):
    mats=dict(zip(DIMS,(w,w2,w1,x2,x1,z)))
    for k,a in mats.items():
        if np.asarray(a).shape!=DIMS[k] or not np.isfinite(a).all():
            raise ValueError('Malformed matrix '+k)
    I=np.eye(2)
    H=objective()
    slacks={'w':w,'w2':w2,'w1':w1,
            'dual_final':np.kron(x2,I)-H,
            'dual_second':np.kron(x1,I)-_pt_last(x2),
            'dual_first':np.kron(z,I)-_pt_last(x1)}
    smallest={k:float(np.linalg.eigvalsh((a+a.conj().T)/2)[0]) for k,a in slacks.items()}
    residuals={'first':float(np.linalg.norm(_pt_last(w1)-np.eye(1),'fro')),
               'second':float(np.linalg.norm(_pt_last(w2)-np.kron(w1,I),'fro')),
               'final':float(np.linalg.norm(_pt_last(w)-np.kron(w2,I),'fro'))}
    herm=max(float(np.linalg.norm(a-a.conj().T,'fro')) for a in mats.values())
    p=float(np.trace(H@w).real)
    d=float(np.trace(z).real)
    gap=d-p
    optimum=reference()['two_query_adaptive_upper_bound']
    valid=(max(residuals.values())<=tol and min(smallest.values())>=-tol and
           herm<=tol and abs(gap)<=tol and abs(p-optimum)<=tol and
           abs(d-optimum)<=tol)
    return {'valid_numeric':bool(valid),'tolerance':tol,
            'primal':p,'dual':d,'duality_gap':gap,
            'analytic_unitary_optimum':optimum,
            'causal_frobenius_residuals':residuals,
            'min_psd_eigenvalues':smallest,'max_hermiticity_error':herm,
            'numerical_not_rigorous':True}


def analytic_check():
    ref=reference()
    w=sequential_comb()
    I=np.eye(2)
    p=float(np.trace(objective()@w['w']).real)
    residuals={'first':float(np.linalg.norm(_pt_last(w['w1'])-np.eye(1),'fro')),
               'second':float(np.linalg.norm(_pt_last(w['w2'])-np.kron(w['w1'],I),'fro')),
               'final':float(np.linalg.norm(_pt_last(w['w'])-np.kron(w['w2'],I),'fro'))}
    min_psd=min(float(np.linalg.eigvalsh((w[k]+w[k].conj().T)/2).min())
                for k in ('w','w2','w1'))
    passed=(abs(p-ref['two_query_adaptive_upper_bound'])<1e-12 and
            abs(ref['parallel_entangled_bell_success']-p)<1e-12 and
            abs(ref['sequential_two_query_success']-p)<1e-12 and
            ref['parallel_product_plus_probe_success']<p-1e-3 and
            max(residuals.values())<1e-12 and min_psd>-1e-12)
    if not passed:raise AssertionError('Independent unitary comb calibration failed')
    return {'valid_analytic_calibration':True,'reference':ref,
            'sequential_comb_primal':p,'causal_frobenius_residuals':residuals,
            'min_sequential_comb_eigenvalue':min_psd,
            'dual_certificate':'GEOMETRIC_ANALYTIC_BOUND; NO_EXACT_SDP_DUAL_MATRIX'}


def _rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


def _ser(a):return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def _validated_solver_status(primal_status, dual_status, verification):
    """Treat solver accuracy labels as provenance, not proofs of optimality.

    'optimal_inaccurate' is acceptable only if the independently reconstructed
    primal/dual matrices pass all existing PSD, causal and objective checks.
    This never upgrades an approximate dual witness to a rigorous certificate.
    """
    allowed={'optimal','optimal_inaccurate'}
    if primal_status not in allowed or dual_status not in allowed:
        raise RuntimeError(f'Unexpected conic solver statuses {primal_status}/{dual_status}')
    if verification.get('valid_numeric') is not True:
        raise RuntimeError('Independent numerical primal/dual/causality check failed: ' +
                           str(verification))
    inaccurate='optimal_inaccurate' in (primal_status,dual_status)
    return ('NUMERIC_VALIDATED_CVXPY_CONIC_SOLVER_INACCURATE; NOT_QCS01'
            if inaccurate else 'NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01')

def run_sdp(*,solver='CLARABEL',dry_run=False):
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY missing. Install pip install -e ".[sdp]"')
    import cvxpy as cp
    if solver not in cp.installed_solvers():raise RuntimeError('Missing conic solver '+solver)
    h=objective();I=np.eye(2)
    w=cp.Variable((32,32),hermitian=True)
    w2=cp.Variable((8,8),hermitian=True)
    w1=cp.Variable((2,2),hermitian=True)
    x2=cp.Variable((16,16),hermitian=True)
    x1=cp.Variable((4,4),hermitian=True)
    z=cp.Variable((1,1),hermitian=True)
    primal=cp.Problem(cp.Maximize(cp.real(cp.trace(h@w))),[
        w>>0,w2>>0,w1>>0,
        cp.partial_trace(w,[2,2,2,2,2],axis=4)==cp.kron(w2,I),
        cp.partial_trace(w2,[2,2,2],axis=2)==cp.kron(w1,I),
        cp.partial_trace(w1,[2],axis=0)==np.eye(1)])
    dual=cp.Problem(cp.Minimize(cp.real(cp.trace(z))),[
        cp.kron(x2,I)-h>>0,
        cp.kron(x1,I)-cp.partial_trace(x2,[2,2,2,2],axis=3)>>0,
        cp.kron(z,I)-cp.partial_trace(x1,[2,2],axis=1)>>0])
    before=_rss_mib();tracemalloc.start();start=time.perf_counter()
    pd=primal.get_problem_data(solver)[0]
    dd=dual.get_problem_data(solver)[0]
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    metrics={'backend':'cvxpy/'+solver,'name':solver,
             'canonical_primal_A_shape':list(pd['A'].shape),
             'canonical_dual_A_shape':list(dd['A'].shape),
             'canonicalization_seconds_both':time.perf_counter()-start,
             'canonicalization_python_tracemalloc_peak_bytes':peak,
             'peak_process_rss_mib_before':before,
             'peak_process_rss_mib_after_canonicalization':_rss_mib(),
             'n_hermitian_real_variables_primal':1092,
             'n_hermitian_real_variables_dual':273,
             'rss_warning':'cumulative process high-water mark; tracemalloc omits native allocations'}
    report={'schema_version':SCHEMA,'scope':SCOPE,
            'analytic_calibration':analytic_check(),'solver':metrics}
    if dry_run:return {**report,'solver_executed':False,'scientific_status':'CAPACITY_ONLY_NO_SOLVER'}
    primal.solve(solver=solver,verbose=False)
    dual.solve(solver=solver,verbose=False)
    metrics.update(primal_status=primal.status,dual_status=dual.status,
                   primal_solve_seconds=primal.solver_stats.solve_time,
                   dual_solve_seconds=dual.solver_stats.solve_time,
                   peak_process_rss_mib_after=_rss_mib())
    if primal.status not in ('optimal','optimal_inaccurate') or dual.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError(f'Unexpected conic solver statuses {primal.status}/{dual.status}')
    variables={'w':w,'w2':w2,'w1':w1,'dual_x2':x2,'dual_x1':x1,'dual_z':z}
    if any(v.value is None for v in variables.values()):raise RuntimeError('Missing witnesses')
    mats={k:v.value for k,v in variables.items()}
    verify=check_numeric(*[mats[k] for k in DIMS])
    scientific_status=_validated_solver_status(primal.status,dual.status,verify)
    metrics['solver_status_inaccurate']='optimal_inaccurate' in (primal.status,dual.status)
    return {**report,'solver_executed':True,
            'scientific_status':scientific_status,
            'verification':verify,
            'witnesses':{k:_ser(v) for k,v in mats.items()}}


def verify_serialized(doc):
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Invalid scientific schema/scope')
    expected=analytic_check()
    calibration=doc.get('analytic_calibration',{})
    if calibration.get('valid_analytic_calibration') is not True:
        raise ValueError('Missing analytic calibration')
    for key in ('sequential_comb_primal','min_sequential_comb_eigenvalue'):
        if abs(float(calibration[key])-expected[key])>1e-10:
            raise ValueError('Altered analytic calibration')
    for key,value in expected['reference'].items():
        reported=calibration.get('reference',{}).get(key)
        if isinstance(value,(int,float)) and not isinstance(value,bool):
            if reported is None or not math.isfinite(float(reported)) or abs(reported-value)>1e-10:
                raise ValueError('Altered analytic reference')
        elif reported!=value:raise ValueError('Altered analytic reference')
    if doc.get('scientific_status')=='CAPACITY_ONLY_NO_SOLVER':
        if doc.get('solver_executed') or 'witnesses' in doc:
            raise ValueError('Dry-run cannot contain executed witnesses')
        return {'capacity_only':True,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
    if not doc.get('solver_executed') or not doc.get('solver',{}).get('backend','').startswith('cvxpy/'):
        raise ValueError('Invalid conic solver provenance')
    vals=doc.get('witnesses',{})
    if set(vals)!=set(DIMS):raise ValueError('Missing or extra witnesses')
    matrices=[]
    for name,shape in DIMS.items():
        witness=vals[name]
        a=np.asarray(witness['real'],dtype=float)+1j*np.asarray(witness['imag'],dtype=float)
        if a.shape!=shape or not np.isfinite(a).all():raise ValueError('Malformed '+name)
        matrices.append(a)
    result=check_numeric(*matrices)
    if not result['valid_numeric']:raise ValueError('Invalid numerical comb witness')
    statuses=doc['solver'].get('primal_status'),doc['solver'].get('dual_status')
    try:
        expected_status=_validated_solver_status(*statuses,result)
    except RuntimeError as exc:
        raise ValueError('Invalid solver status: '+str(exc)) from exc
    if doc.get('scientific_status')!=expected_status:
        raise ValueError('Scientific status does not match solver accuracy provenance')
    for key in ('primal','dual','duality_gap'):
        val=float(doc.get('verification',{})[key])
        if not math.isfinite(val) or abs(val-result[key])>1e-10:
            raise ValueError('Tampered numerical objective '+key)
    if doc['verification'].get('valid_numeric') is not True:
        raise ValueError('Falsified verification status')
    return {**result,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
