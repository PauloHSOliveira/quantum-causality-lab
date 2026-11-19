"""Full Hermitian two-slot FO comb SDP with explicit causality and exact LP witness.

Task: discriminate two hypotheses for *known classical promised* quantum channels
A_h and B_h, queried in the fixed physical order A then B, with adaptive input
to B permitted. Both channels measure in the computational basis and produce
classical outputs. Classical benchmark: 15/16 adaptive vs 7/8 fixed B input.

External preparation P has dimension 1, final guess F has dimension 2.
Tensor order: I1 O1 I2 O2 F. The full process W is 32x32; prefixes W2 (8x8)
and W1 (2x2) are unconstrained Hermitian PSD aside from the causal equalities.

This is a general two-slot FO SDP, NOT a quantum switch and NOT QCS-01.
"""
from __future__ import annotations
from fractions import Fraction as F
import importlib.util
import resource
import sys
import time
import tracemalloc
import numpy as np

SCHEMA = 'QCL-S4-FO-TWO-SLOT-1'
SCOPE = 'TWO_SLOT_GENERAL_HERMITIAN_FO_COMB_CLASSICAL_CHANNEL_DISCRIMINATION; NOT_QCS01'
DIMS = {'w':(32,32),'w2':(8,8),'w1':(2,2),
        'dual_x2':(16,16),'dual_x1':(4,4),'dual_z':(1,1)}
# A and B are classical CPTP channels of input/output dimension 2.
A_OUT = ((F(3,4),F(1,4)),(F(1,4),F(3,4)))
B_OUT1 = ((F(1),F(3,4)),(F(1,4),F(0)))


def p_b(h, i2, o2):
    p = B_OUT1[h][i2]
    return p if o2 == 1 else 1-p


def idx_w(i1,o1,i2,o2,f):
    return ((((i1*2+o1)*2+i2)*2+o2)*2+f)


def idx_w2(i1,o1,i2):
    return (i1*2+o1)*2+i2


def idx_x2(i1,o1,i2,o2):
    return ((i1*2+o1)*2+i2)*2+o2


def objective_diagonal():
    """Exact H diagonals (32), with Choi ordering input⊗output."""
    return tuple(F(1,2)*A_OUT[f][o1]*p_b(f,i2,o2)
                 for i1 in range(2) for o1 in range(2) for i2 in range(2)
                 for o2 in range(2) for f in range(2))


def _pt_last(a, d=2):
    if a.shape[0]%d or a.shape[0]!=a.shape[1]:
        raise ValueError('Invalid partial-trace dimension')
    n=a.shape[0]//d
    return np.einsum('ikjk->ij',a.reshape(n,d,n,d),optimize=True)


def _arrays_from_rationals(cert):
    names=('w','w2','w1','dual_x2','dual_x1','dual_z')
    return {name:np.diag(np.asarray([float(F(v)) for v in cert['diagonal_witnesses'][name]],dtype=np.complex128))
            for name in names}


def exact_certificate():
    """An exact rational global optimum for the full Hermitian two-slot SDP.

    Diagonal primal witnesses are physically valid (no hidden restrictions on
    the SDP). The diagonal dual is feasible for the unrestricted PSD cone:
    each dual slack is diagonal with nonnegative rational entries.
    Both objectives match exactly at 15/16. Thus the general comb optimum is
    15/16, *not merely the optimum of the diagonal LP restriction*.
    """
    h = objective_diagonal()
    # Backward Bellman dual: choose the best final guess, second input, first input.
    x2 = [max(h[idx_w(i1,o1,i2,o2,f)] for f in range(2))
          for i1 in range(2) for o1 in range(2) for i2 in range(2) for o2 in range(2)]
    x1 = [max(sum(x2[idx_x2(i1,o1,i2,o2)] for o2 in range(2)) for i2 in range(2))
          for i1 in range(2) for o1 in range(2)]
    z = max(sum(x1[i1*2+o1] for o1 in range(2)) for i1 in range(2))
    # Construct a deterministic adaptive physical comb (i1=0, select i2
    # after observing o1, and then report the MAP hypothesis for o2).
    w1 = [F(1),F(0)]
    w2 = [F(0)]*8
    w = [F(0)]*32
    choices=[]
    for o1 in range(2):
        best_i2=max(range(2),key=lambda i2:sum(x2[idx_x2(0,o1,i2,o2)] for o2 in range(2)))
        choices.append(best_i2)
        w2[idx_w2(0,o1,best_i2)]=F(1)
        for o2 in range(2):
            guess=max(range(2),key=lambda f:h[idx_w(0,o1,best_i2,o2,f)])
            w[idx_w(0,o1,best_i2,o2,guess)]=F(1)
    p=sum((h[i]*w[i] for i in range(32)),F(0))
    # Direct exact checks of PSD (diagonal), every causal equality, all dual
    # PSD slacks and equality of objectives.
    checks={
        'primal_psd_w':all(v>=0 for v in w),
        'primal_psd_w2':all(v>=0 for v in w2),
        'primal_psd_w1':all(v>=0 for v in w1),
        'causal_first':sum(w1,F(0))==1,
        'causal_second':all(sum(w2[idx_w2(i1,o1,i2)] for i2 in range(2))==w1[i1]
                             for i1 in range(2) for o1 in range(2)),
        'causal_final':all(sum(w[idx_w(i1,o1,i2,o2,f)] for f in range(2))==w2[idx_w2(i1,o1,i2)]
                            for i1 in range(2) for o1 in range(2)
                            for i2 in range(2) for o2 in range(2)),
        'dual_final_psd':all(x2[idx_x2(i1,o1,i2,o2)]>=h[idx_w(i1,o1,i2,o2,f)]
                       for i1 in range(2) for o1 in range(2) for i2 in range(2)
                       for o2 in range(2) for f in range(2)),
        'dual_second_psd':all(x1[i1*2+o1]>=sum(x2[idx_x2(i1,o1,i2,o2)] for o2 in range(2))
                           for i1 in range(2) for o1 in range(2) for i2 in range(2)),
        'dual_first_psd':all(z>=sum(x1[i1*2+o1] for o1 in range(2)) for i1 in range(2)),
        'exact_strong_duality':p==z==F(15,16),
        'adaptive_advantage_over_fixed_input':p-F(7,8)==F(1,16),
    }
    if not all(checks.values()):
        raise AssertionError(f'Exact primal/dual comb certificate invalid: {checks}')
    return {'schema_version':SCHEMA,'scope':SCOPE,'evidence':'EXACT_RATIONAL_DIAGONAL_WITNESSES_FULL_HERMITIAN_CONE',
            'objective_primal':str(p),'objective_dual':str(z),'gap':str(z-p),
            'nonadaptive_fixed_B_input_optimum':'7/8',
            'adaptation_advantage':'1/16',
            'chosen_second_input_by_first_output':choices,
            'checks':checks,
            'diagonal_witnesses':{'w':[str(x) for x in w],
                                  'w2':[str(x) for x in w2],
                                  'w1':[str(x) for x in w1],
                                  'dual_x2':[str(x) for x in x2],
                                  'dual_x1':[str(x) for x in x1],
                                  'dual_z':[str(z)]}}


def _hermitian_data(obj):
    a=np.asarray(obj['real'],dtype=float)+1j*np.asarray(obj['imag'],dtype=float)
    if a.ndim!=2 or a.shape[0]!=a.shape[1] or not np.isfinite(a).all():
        raise ValueError('Malformed / nonfinite witness matrix')
    return a


def check_numeric(w,w2,w1,x2,x1,z,*,tol=2e-6):
    matrices={'w':w,'w2':w2,'w1':w1,'dual_x2':x2,'dual_x1':x1,'dual_z':z}
    for name,a in matrices.items():
        if a.shape!=DIMS[name] or not np.isfinite(a).all():
            raise ValueError(f'Invalid witness {name} size/value')
    h=np.diag(np.asarray([float(v) for v in objective_diagonal()],dtype=np.complex128))
    i2=np.eye(2)
    slacks={
        'w':w,'w2':w2,'w1':w1,
        'dual_final':np.kron(x2,i2)-h,
        'dual_second':np.kron(x1,i2)-_pt_last(x2),
        'dual_first':np.kron(z,i2)-_pt_last(x1),
    }
    minimum={key:float(np.linalg.eigvalsh((a+a.conj().T)/2)[0]) for key,a in slacks.items()}
    anti={key:float(np.linalg.norm(a-a.conj().T,'fro')) for key,a in matrices.items()}
    residual={
        'first':float(np.linalg.norm(_pt_last(w1)-np.eye(1),'fro')),
        'second':float(np.linalg.norm(_pt_last(w2)-np.kron(w1,i2),'fro')),
        'final':float(np.linalg.norm(_pt_last(w)-np.kron(w2,i2),'fro')),
    }
    p=float(np.trace(h@w).real)
    d=float(np.trace(z).real)
    gap=d-p
    valid=(max(anti.values())<=tol and min(minimum.values())>=-tol and
           max(residual.values())<=tol and -tol<=gap<=tol and
           abs(p-15/16)<=tol and abs(d-15/16)<=tol)
    return {'valid_numeric':bool(valid),'tolerance':tol,
            'causal_frobenius_residuals':residual,
            'min_psd_eigenvalues':minimum,
            'max_hermiticity_error':max(anti.values()),
            'primal':p,'dual':d,'duality_gap':gap,
            'analytic_optimum':15/16,'numerical_not_rigorous':True}


def _rss_mib():
    value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value/(1024**2) if sys.platform=='darwin' else value/1024


def _serialize_complex(a):
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def run_two_slot(*,solver='CLARABEL',dry_run=False):
    """Solve the unrestricted-Hermitian causal comb, optional capacity-only mode."""
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY_MISSING: install pip install -e ".[sdp]"')
    import cvxpy as cp
    if solver not in cp.installed_solvers():
        raise RuntimeError(f'CONIC_SOLVER_MISSING: {solver}')
    w=cp.Variable((32,32),hermitian=True)
    w2=cp.Variable((8,8),hermitian=True)
    w1=cp.Variable((2,2),hermitian=True)
    x2=cp.Variable((16,16),hermitian=True)
    x1=cp.Variable((4,4),hermitian=True)
    z=cp.Variable((1,1),hermitian=True)
    eye2=np.eye(2)
    h=np.diag(np.asarray([float(a) for a in objective_diagonal()],dtype=np.complex128))
    primal=cp.Problem(cp.Maximize(cp.real(cp.trace(h@w))),[
        w>>0,w2>>0,w1>>0,
        cp.partial_trace(w,[2,2,2,2,2],axis=4)==cp.kron(w2,eye2),
        cp.partial_trace(w2,[2,2,2],axis=2)==cp.kron(w1,eye2),
        cp.partial_trace(w1,[2],axis=0)==np.eye(1),
    ])
    dual=cp.Problem(cp.Minimize(cp.real(cp.trace(z))),[
        cp.kron(x2,eye2)-h>>0,
        cp.kron(x1,eye2)-cp.partial_trace(x2,[2,2,2,2],axis=3)>>0,
        cp.kron(z,eye2)-cp.partial_trace(x1,[2,2],axis=1)>>0,
    ])
    before=_rss_mib();start=time.perf_counter();tracemalloc.start()
    pd=primal.get_problem_data(solver)[0]
    dd=dual.get_problem_data(solver)[0]
    _,python_peak=tracemalloc.get_traced_memory()
    tracemalloc.stop();canon_time=time.perf_counter()-start
    solver_info={'backend':'cvxpy/'+solver,'name':solver,
                 'canonical_primal_A_shape':list(pd['A'].shape),
                 'canonical_dual_A_shape':list(dd['A'].shape),
                 'canonicalization_seconds_both':canon_time,
                 'canonicalization_python_tracemalloc_peak_bytes':python_peak,
                 'peak_process_rss_mib_before':before,
                 'peak_process_rss_mib_after_canonicalization':_rss_mib(),
                 'n_real_scalar_variables_primal':1092,
                 'n_real_scalar_variables_dual':273,
                 'raw_causal_equality_entries_hermitian':273,
                 'n_psd_blocks_primal':3,'n_psd_blocks_dual':3,
                 'rss_warning':'ru_maxrss is cumulative; tracemalloc excludes native allocations'}
    if dry_run:
        return {'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':False,
                'scientific_status':'CAPACITY_ONLY_NO_SOLVER',
                'analytic_certificate':exact_certificate(),
                'solver':solver_info}
    primal.solve(solver=solver,verbose=False)
    dual.solve(solver=solver,verbose=False)
    solver_info.update(primal_status=primal.status,dual_status=dual.status,
                       primal_solve_seconds=primal.solver_stats.solve_time,
                       dual_solve_seconds=dual.solver_stats.solve_time,
                       peak_process_rss_mib_after=_rss_mib())
    if primal.status not in ('optimal','optimal_inaccurate') or dual.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError(f'Conic solver status failed: {primal.status}/{dual.status}')
    vars_={'w':w,'w2':w2,'w1':w1,'dual_x2':x2,'dual_x1':x1,'dual_z':z}
    if any(x.value is None for x in vars_.values()):
        raise RuntimeError('Conic solver did not return all primal/dual witnesses')
    mat={k:x.value for k,x in vars_.items()}
    verification=check_numeric(*[mat[k] for k in DIMS])
    if not verification['valid_numeric']:
        raise RuntimeError('Independent numeric comb check failed; no final success reported')
    return {'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':True,
            'scientific_status':'NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01',
            'analytic_certificate':exact_certificate(),
            'verification':verification,
            'witnesses':{k:_serialize_complex(v) for k,v in mat.items()},
            'solver':solver_info}


def verify_serialized(document):
    if document.get('scope')!=SCOPE or document.get('schema_version')!=SCHEMA:
        raise ValueError('Invalid scientific scope or schema')
    if document.get('analytic_certificate')!=exact_certificate():
        raise ValueError('Rational certificate altered')
    if document.get('scientific_status')=='CAPACITY_ONLY_NO_SOLVER':
        if document.get('solver_executed') or 'witnesses' in document:
            raise ValueError('Invalid dry-run provenance')
        return {'capacity_only':True,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
    if not document.get('solver_executed') or not document.get('solver',{}).get('backend','').startswith('cvxpy/'):
        raise ValueError('Invalid conic execution provenance')
    if set(document.get('witnesses',{}))!=set(DIMS):
        raise ValueError('Missing or extra witness')
    matrices={k:_hermitian_data(document['witnesses'][k]) for k in DIMS}
    r=check_numeric(*[matrices[k] for k in DIMS])
    if not r['valid_numeric']:
        raise ValueError('Reconstructed primal-dual witness failed')
    for label in ('primal','dual','duality_gap'):
        if abs(r[label]-float(document['verification'][label]))>1e-10:
            raise ValueError('Tampered claimed SDP optimum')
    if document['verification'].get('valid_numeric') is not True:
        raise ValueError('Tampered verification status')
    return {**r,'verifier_solver_calls':0,'qcs01_status':'UNKNOWN'}
