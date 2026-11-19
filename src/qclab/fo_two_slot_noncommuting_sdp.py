"""Two-slot general Hermitian causal-comb SDP for noncommuting replacement channels.

This task uses two calls to the SAME replacement channel Phi_h(X)=Tr(X)rho_h.
The goal is binary hypothesis discrimination, NOT quantum switch simulation/QCS-01.
Physical order I1,O1,I2,O2,F, with 2-dimensional ports throughout.
"""
from __future__ import annotations
import importlib.util
import resource
import sys
import time
import tracemalloc
import numpy as np

SCHEMA = 'QCL-S4-FO-TWO-SLOT-NONCOMMUTING-1'
SCOPE = 'TWO_SLOT_GENERAL_HERMITIAN_CAUSAL_COMB_NONCOMMUTING_REPLACEMENT_DISCRIMINATION; NOT_QCS01'
DIMS = {'w':(32,32),'w2':(8,8),'w1':(2,2),
        'dual_x2':(16,16),'dual_x1':(4,4),'dual_z':(1,1)}


def states():
    rho0=np.diag([.8,.2]).astype(np.complex128)
    rho1=np.array([[.5,.4],[.4,.5]],dtype=np.complex128)
    return rho0,rho1


def _partial_last(mat,d=2):
    n=mat.shape[0]//d
    return np.einsum('ikjk->ij',mat.reshape(n,d,n,d),optimize=True)


def channel_choi(rho):
    # Choi J(Phi_h) on I,O, with Tr_O J=I_I.
    return np.kron(np.eye(2),rho)


def reward_matrix():
    # Choi link pairing requires the transpose on slot operators. These
    # benchmark density matrices are real symmetric, so rho.T = rho.
    h=np.zeros((32,32),dtype=np.complex128)
    for hypothesis,rho in enumerate(states()):
        projector=np.diag([int(f==hypothesis) for f in range(2)])
        h+=.5*np.kron(np.kron(channel_choi(rho).T,channel_choi(rho).T),projector)
    return h


def helstrom_reference():
    r0,r1=states();s0=np.kron(r0,r0);s1=np.kron(r1,r1)
    diff=s0-s1
    vals,vecs=np.linalg.eigh(diff)
    positive=vals>1e-12
    effect=(vecs[:,positive]@vecs[:,positive].conj().T).astype(np.complex128)
    # Helstrom dual optimum Y = (sigma0+sigma1+|sigma0-sigma1|)/4
    absolute=vecs@np.diag(np.abs(vals))@vecs.conj().T
    dual_y=(s0+s1+absolute)/4
    optimum=.5+.25*float(np.sum(np.abs(vals)))
    diagonal=.5+.25*float(np.sum(np.abs(np.diag(diff))))
    return {'sigma0':s0,'sigma1':s1,'effect':effect,'dual_y':dual_y,
            'optimum':optimum,'diagonal_only_optimum':diagonal,
            'basis_diagonal_advantage':optimum-diagonal,
            'commutator_norm':float(np.linalg.norm(r0@r1-r1@r0,'fro'))}


def analytic_comb_witnesses():
    """Explicit general-comb primal and dual witnesses from Helstrom solution.

    Both calls discard the input; W stores the first output until the second
    arrives, then performs an entangled POVM on O1,O2. Dual lifts the Helstrom
    dual Y to the process-tensor dual via identity on both channel inputs.
    """
    ref=helstrom_reference();m=ref['effect'];yh=ref['dual_y']
    w=np.zeros(DIMS['w'],dtype=np.complex128)
    w2=np.zeros(DIMS['w2'],dtype=np.complex128)
    w1=np.diag([1.,0.]).astype(np.complex128)
    x2=np.zeros(DIMS['dual_x2'],dtype=np.complex128)
    x1=np.kron(np.eye(2),_partial_last(yh).T)
    z=np.array([[np.trace(yh)]],dtype=np.complex128)
    for o1 in range(2):
        w2[4*0+2*o1,4*0+2*o1]=1  # i1=0, i2=0
    for o1 in range(2):
        for o2 in range(2):
            for q1 in range(2):
                for q2 in range(2):
                    a=2*o1+o2;b=2*q1+q2
                    for f in range(2):
                        effect=m if f==0 else np.eye(4)-m
                        # CP measurement Choi = effect^T ⊗ |f><f|.
                        i=((((0*2+o1)*2+0)*2+o2)*2+f)
                        j=((((0*2+q1)*2+0)*2+q2)*2+f)
                        w[i,j]=effect[b,a]
                    for i1 in range(2):
                        for i2 in range(2):
                            i=((i1*2+o1)*2+i2)*2+o2
                            j=((i1*2+q1)*2+i2)*2+q2
                            x2[i,j]=yh[b,a]  # Choi dual on transposed slot states
    return {'w':w,'w2':w2,'w1':w1,'dual_x2':x2,
            'dual_x1':x1,'dual_z':z}


def check_numeric(w,w2,w1,x2,x1,z,*,tol=2e-6):
    mats={'w':w,'w2':w2,'w1':w1,'dual_x2':x2,'dual_x1':x1,'dual_z':z}
    for name,m in mats.items():
        if m.shape!=DIMS[name] or not np.isfinite(m).all():
            raise ValueError('Invalid witness matrix '+name)
    h=reward_matrix();eye2=np.eye(2)
    slacks={'w':w,'w2':w2,'w1':w1,
            'dual_final':np.kron(x2,eye2)-h,
            'dual_second':np.kron(x1,eye2)-_partial_last(x2),
            'dual_first':np.kron(z,eye2)-_partial_last(x1)}
    herm={k:float(np.linalg.norm(v-v.conj().T,'fro')) for k,v in mats.items()}
    eigs={k:float(np.linalg.eigvalsh((v+v.conj().T)/2)[0]) for k,v in slacks.items()}
    causal={'first':float(np.linalg.norm(_partial_last(w1)-np.eye(1),'fro')),
            'second':float(np.linalg.norm(_partial_last(w2)-np.kron(w1,eye2),'fro')),
            'final':float(np.linalg.norm(_partial_last(w)-np.kron(w2,eye2),'fro'))}
    p=float(np.trace(h@w).real);d=float(np.trace(z).real);gap=d-p
    ref=helstrom_reference()
    is_valid=(max(herm.values())<=tol and min(eigs.values())>=-tol and
              max(causal.values())<=tol and -tol<=gap<=tol and
              abs(p-ref['optimum'])<=tol and abs(d-ref['optimum'])<=tol)
    return {'valid_numeric':bool(is_valid),'tolerance':tol,'primal':p,'dual':d,
            'duality_gap':gap,'analytic_helstrom_optimum':ref['optimum'],
            'diagonal_only_optimum':ref['diagonal_only_optimum'],
            'advantage_over_diagonal_only':ref['basis_diagonal_advantage'],
            'causal_frobenius_residuals':causal,'min_psd_eigenvalues':eigs,
            'max_hermiticity_error':max(herm.values()),
            'numerical_not_rigorous':True}


def verify_analytic_construction():
    ref=helstrom_reference(); w=analytic_comb_witnesses()
    check=check_numeric(*[w[k] for k in DIMS],tol=1e-9)
    if not check['valid_numeric']:
        raise AssertionError('Explicit compositional causal witnesses invalid')
    return {'scope':SCOPE,'reference':{k:ref[k] for k in
             ('optimum','diagonal_only_optimum','basis_diagonal_advantage','commutator_norm')},
            'witness_verification':check,
            'status':'ANALYTIC_HELSTROM_BOUND_AND_NUMERICAL_CAUSAL_WITNESS; NOT_EXACT_RATIONAL_CERTIFICATE'}


def _rss_mib():
    v=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return v/(1024**2) if sys.platform=='darwin' else v/1024


def _complex_data(arr):
    return {'real':np.asarray(arr).real.tolist(),'imag':np.asarray(arr).imag.tolist()}


def run_sdp(*,solver='CLARABEL',dry_run=False):
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY not installed; use pip install -e ".[sdp]"')
    import cvxpy as cp
    if solver not in cp.installed_solvers():
        raise RuntimeError('Requested solver is unavailable: '+solver)
    h=reward_matrix();i2=np.eye(2)
    w=cp.Variable((32,32),hermitian=True);w2=cp.Variable((8,8),hermitian=True)
    w1=cp.Variable((2,2),hermitian=True)
    x2=cp.Variable((16,16),hermitian=True);x1=cp.Variable((4,4),hermitian=True)
    z=cp.Variable((1,1),hermitian=True)
    primal=cp.Problem(cp.Maximize(cp.real(cp.trace(h@w))),[
        w>>0,w2>>0,w1>>0,
        cp.partial_trace(w,[2,2,2,2,2],axis=4)==cp.kron(w2,i2),
        cp.partial_trace(w2,[2,2,2],axis=2)==cp.kron(w1,i2),
        cp.partial_trace(w1,[2],axis=0)==np.eye(1),
    ])
    # cp.partial_trace is used instead of a tensor of constant nested lists.
    dual=cp.Problem(cp.Minimize(cp.real(cp.trace(z))),[
        cp.kron(x2,i2)-h>>0,
        cp.kron(x1,i2)-cp.partial_trace(x2,[2,2,2,2],axis=3)>>0,
        cp.kron(z,i2)-cp.partial_trace(x1,[2,2],axis=1)>>0,
    ])
    rss_before=_rss_mib();tracemalloc.start();tic=time.perf_counter()
    pd=primal.get_problem_data(solver)[0];dd=dual.get_problem_data(solver)[0]
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    resource_info={'name':solver,'backend':'cvxpy/'+solver,
                   'canonical_primal_A_shape':list(pd['A'].shape),
                   'canonical_dual_A_shape':list(dd['A'].shape),
                   'canonicalization_seconds_both':time.perf_counter()-tic,
                   'canonicalization_tracemalloc_peak_bytes':peak,
                   'peak_process_rss_mib_before':rss_before,
                   'peak_process_rss_mib_after_canonicalization':_rss_mib(),
                   'memory_warning':'RSS is a cumulative process high-water mark; tracemalloc excludes native allocations'}
    doc={'schema_version':SCHEMA,'scope':SCOPE,'analytic_reference':verify_analytic_construction(),
         'solver':resource_info}
    if dry_run:
        return {**doc,'solver_executed':False,'scientific_status':'CAPACITY_ONLY_NO_SOLVER'}
    primal.solve(solver=solver,verbose=False)
    dual.solve(solver=solver,verbose=False)
    resource_info.update(primal_status=primal.status,dual_status=dual.status,
                         primal_solve_seconds=primal.solver_stats.solve_time,
                         dual_solve_seconds=dual.solver_stats.solve_time,
                         peak_process_rss_mib_after=_rss_mib())
    if primal.status not in ('optimal','optimal_inaccurate') or dual.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError(f'Conic solver status {primal.status}/{dual.status}')
    vars={'w':w,'w2':w2,'w1':w1,'dual_x2':x2,'dual_x1':x1,'dual_z':z}
    if any(v.value is None for v in vars.values()):raise RuntimeError('No primal/dual solution')
    matrices={name:var.value for name,var in vars.items()}
    verification=check_numeric(*[matrices[name] for name in DIMS])
    if not verification['valid_numeric']:
        raise RuntimeError('Independent witness verification failed')
    return {**doc,'solver_executed':True,
            'scientific_status':'NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01',
            'verification':verification,
            'witnesses':{name:_complex_data(matrix) for name,matrix in matrices.items()}}


def verify_serialized(doc):
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE:
        raise ValueError('Invalid scientific schema/scope')
    expected=verify_analytic_construction()
    def _same_reported_reference(a,b):
        if isinstance(a,dict) and isinstance(b,dict):
            return a.keys()==b.keys() and all(_same_reported_reference(a[k],b[k]) for k in a)
        if isinstance(a,(float,int)) and isinstance(b,(float,int)) and not isinstance(a,bool) and not isinstance(b,bool):
            return bool(np.isfinite(a) and np.isfinite(b) and abs(a-b)<=1e-10)
        return a==b
    if not _same_reported_reference(doc.get('analytic_reference'),expected):
        raise ValueError('Incorrect analytic reference')
    if doc.get('scientific_status')=='CAPACITY_ONLY_NO_SOLVER':
        if doc.get('solver_executed') or 'witnesses' in doc:
            raise ValueError('Malformed capacity-only report')
        return {'capacity_only':True,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
    if not doc.get('solver_executed') or not doc.get('solver',{}).get('backend','').startswith('cvxpy/'):
        raise ValueError('Invalid conic solver provenance')
    wdata=doc.get('witnesses',{})
    if set(wdata)!=set(DIMS):
        raise ValueError('Missing or extra witness matrices')
    matrices=[]
    for name,shape in DIMS.items():
        value=wdata[name]
        a=np.asarray(value['real'],dtype=float)+1j*np.asarray(value['imag'],dtype=float)
        if a.shape!=shape or not np.isfinite(a).all():
            raise ValueError('Malformed witness: '+name)
        matrices.append(a)
    verification=check_numeric(*matrices)
    if not verification['valid_numeric']:
        raise ValueError('Invalid numeric primal/dual or causal conditions')
    claimed=doc.get('verification',{})
    for attr in ('primal','dual','duality_gap'):
        if abs(verification[attr]-float(claimed[attr]))>1e-10:
            raise ValueError('Tampered numerical objective')
    if claimed.get('valid_numeric') is not True:
        raise ValueError('Tampered verification status')
    return {**verification,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
