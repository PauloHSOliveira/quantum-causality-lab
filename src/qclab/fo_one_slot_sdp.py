"""A genuinely causal one-slot quantum-comb SDP, with a small exact benchmark.

Physical systems: P,I,O,F, each qubit; Choi ordering input before output.
The channel slot is unknown, replacement Phi_h(X)=Tr(X)rho_h. For a fixed
input |0><0|_P, the output F is measured in {|0>,|1>} to guess h.

Primal variables W>=0 on P I O F and W1>=0 on P I:
 Tr_F(W) = W1 (tensor) I_O,  Tr_I(W1) = I_P.

Dual variables X on P I O and Y on P:
 X (tensor) I_F >= H,  Y (tensor) I_I >= Tr_O(X), minimize Tr(Y).

This is a full one-slot deterministic comb *for this one-slot task*, NOT
FO with four slots and NOT the QCS-01 quantum switch problem.
"""
from __future__ import annotations
from fractions import Fraction as F
import importlib.util
import resource
import sys
import time
import tracemalloc
import numpy as np
from .certification import (matrix as matq, eye, add, sub, scale, kron,
                             inner, trace, psd_exact, choi_identity,
                             serialize_matrix)
from .quantum_tester_sdp import rational_states, exact_one_slot_witness

SCHEMA='QCL-S4-FO-ONE-SLOT-1'
SCOPE='ONE_SLOT_GENERAL_QUANTUM_COMB_CAUSAL_SDP_REPLACEMENT_DISCRIMINATION; NOT_QCS01'


def rational_problem():
    r0,r1=rational_states()
    p0=matq([[1,0],[0,0]]); p1=matq([[0,0],[0,1]])
    i2=eye(2)
    h=scale(F(1,2),add(kron(kron(kron(p0,i2),r0),p0),
                         kron(kron(kron(p0,i2),r1),p1)))
    return r0,r1,p0,p1,h


def _tr_last(a, dim_last=2):
    # All matrices appearing here use the subsystem-to-be-traced as last axis.
    d=len(a)//dim_last
    return matq([[sum((a[i*dim_last+k][j*dim_last+k] for k in range(dim_last)),F(0))
                  for j in range(d)] for i in range(d)])


def exact_one_slot_comb_witness():
    """Independent, compositional PSD certificate, with rational scalars.

    Avoid declaring a generic 16x16 determinant certificate: PSD is proved
    instead from Kronecker products/direct sums of checked 2x2 PSD factors.
    """
    r0,r1,p0,p1,h=rational_problem()
    i2=eye(2);mid=exact_one_slot_witness()
    m=matq(mid['primal_m']); yh=matq(mid['dual_y'])
    pre=choi_identity(2)
    post=add(kron(m,p0),kron(sub(i2,m),p1))  # Both effects are real symmetric.
    w=kron(pre,post)
    x=kron(kron(p0,i2),yh)
    y=scale(F(3,4),p0)
    sx=sub(kron(x,i2),h)
    sy=sub(kron(y,i2),_tr_last(x))
    ax=add(kron(sub(yh,scale(F(1,2),r0)),p0),
           kron(sub(yh,scale(F(1,2),r1)),p1))
    expected_sx=kron(kron(p0,i2),ax)
    checks={
      'pre_choi_psd_by_rank_one':pre==choi_identity(2),
      'post_choi_psd_by_povm_factors':psd_exact(m) and psd_exact(sub(i2,m)),
      'primal_w_psd_by_kron':psd_exact(pre) and psd_exact(post),
      'w1_psd':psd_exact(pre),
      'first_trace':_tr_last(pre)==i2,
      'final_trace':_tr_last(w)==kron(pre,i2),
      'dual_slack_factorization':sx==expected_sx,
      'dual_slack_x_psd_by_factors':psd_exact(sub(yh,scale(F(1,2),r0)))
                              and psd_exact(sub(yh,scale(F(1,2),r1))),
      'dual_slack_y_zero':sy==scale(0,eye(4)),
      'rational_primal_eq_dual':inner(h,w)==trace(y)==F(3,4),
    }
    # note: PSD(pre) / PSD(post) are 4x4 and cheap exact principal minors;
    # we intentionally do NOT call psd_exact on W or sx (both 16x16).
    if not all(checks.values()):
        raise AssertionError('Exact compositional one-slot comb certificate failed')
    return {'schema_version':SCHEMA,'scope':SCOPE,'evidence':'EXACT_COMPOSITIONAL_RATIONAL',
            'checks':checks,'objective_primal':str(inner(h,w)),
            'objective_dual':str(trace(y)), 'gap':str(trace(y)-inner(h,w)),
            'w_real':serialize_matrix(w),'w1_real':serialize_matrix(pre),
            'dual_x_real':serialize_matrix(x),'dual_y_real':serialize_matrix(y)}


def real_problem():
    _,_,_,_,h=rational_problem()
    return np.array([[float(x) for x in row] for row in h],dtype=np.complex128)


def _rss_mib():
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss/(1024**2) if sys.platform=='darwin' else rss/1024


def _serialize_complex(a):
    a=np.asarray(a,dtype=np.complex128)
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def _deserialize_complex(obj,shape):
    a=np.asarray(obj['real'],dtype=float)+1j*np.asarray(obj['imag'],dtype=float)
    if a.shape!=shape or not np.isfinite(a).all():
        raise ValueError('Invalid complex matrix shape / nonfinite entry')
    return a


def _partial_last_numeric(a,dim_last=2):
    n=a.shape[0]//dim_last
    return np.einsum('ikjk->ij',a.reshape(n,dim_last,n,dim_last),optimize=True)


def check_numeric(w,w1,x,y,*,tol=2e-6):
    """Independent of solver; checks primal, dual and strong duality gap."""
    w=np.asarray(w,complex);w1=np.asarray(w1,complex)
    x=np.asarray(x,complex);y=np.asarray(y,complex)
    if tuple(z.shape for z in (w,w1,x,y))!=((16,16),(4,4),(8,8),(2,2)):
        raise ValueError('Unexpected FO one-slot dimensions')
    if not all(np.isfinite(z).all() for z in (w,w1,x,y)):
        raise ValueError('Nonfinite witness')
    h=real_problem();i2=np.eye(2)
    slacks={'w':w,'w1':w1,'dual_x':np.kron(x,i2)-h,
            'dual_y':np.kron(y,i2)-_partial_last_numeric(x)}
    herm={k:float(np.linalg.norm(v-v.conj().T,'fro')) for k,v in slacks.items()}
    eig={k:float(np.linalg.eigvalsh((v+v.conj().T)/2)[0]) for k,v in slacks.items()}
    errs={'first':float(np.linalg.norm(_partial_last_numeric(w1)-i2,'fro')),
          'final':float(np.linalg.norm(_partial_last_numeric(w)-np.kron(w1,i2),'fro'))}
    primal=float(np.trace(h@w).real);dual=float(np.trace(y).real)
    gap=dual-primal
    valid=max(herm.values())<=tol and min(eig.values())>=-tol and max(errs.values())<=tol \
      and -tol<=gap<=tol and abs(primal-.75)<=tol and abs(dual-.75)<=tol
    return {'valid_numeric':bool(valid),'tolerance':tol,
            'causal_frobenius_residuals':errs,
            'min_psd_eigenvalues':eig,'max_hermiticity_error':max(herm.values()),
            'primal':primal,'dual':dual,'duality_gap':gap,
            'analytic_optimum':.75,'numerical_not_rigorous':True}


def run_one_slot_comb(*,solver='CLARABEL'):
    if importlib.util.find_spec('cvxpy') is None:
        raise RuntimeError('CVXPY_MISSING: install pip install -e ".[sdp]"')
    import cvxpy as cp
    if solver not in cp.installed_solvers():
        raise RuntimeError(f'CONIC_SOLVER_MISSING: {solver}')
    h=real_problem();i2=np.eye(2)
    w=cp.Variable((16,16),hermitian=True)
    w1=cp.Variable((4,4),hermitian=True)
    x=cp.Variable((8,8),hermitian=True)
    y=cp.Variable((2,2),hermitian=True)
    primal=cp.Problem(cp.Maximize(cp.real(cp.trace(h@w))),[
        w>>0,w1>>0,
        cp.partial_trace(w,[2,2,2,2],axis=3)==cp.kron(w1,i2),
        cp.partial_trace(w1,[2,2],axis=1)==i2,
    ])
    dual=cp.Problem(cp.Minimize(cp.real(cp.trace(y))),[
        cp.kron(x,i2)-h>>0,
        cp.kron(y,i2)-cp.partial_trace(x,[2,2,2],axis=2)>>0,
    ])
    before=_rss_mib();tracemalloc.start();start=time.perf_counter()
    pdat=primal.get_problem_data(solver)[0]
    ddat=dual.get_problem_data(solver)[0]
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    canonical_seconds=time.perf_counter()-start
    primal.solve(solver=solver,verbose=False)
    dual.solve(solver=solver,verbose=False)
    if primal.status not in ('optimal','optimal_inaccurate') or dual.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError(f'SDP solver failed: primal={primal.status} dual={dual.status}')
    if any(v.value is None for v in (w,w1,x,y)):
        raise RuntimeError('Solver returned no usable witnesses')
    verify=check_numeric(w.value,w1.value,x.value,y.value)
    if not verify['valid_numeric']:
        raise RuntimeError('Independent numerical primal/dual/causality verification failed')
    analytic=exact_one_slot_comb_witness()
    return {'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':True,
            'scientific_status':'NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01',
            'analytic_certificate':analytic,
            'verification':verify,
            'witnesses':{'w':_serialize_complex(w.value),
                         'w1':_serialize_complex(w1.value),
                         'dual_x':_serialize_complex(x.value),
                         'dual_y':_serialize_complex(y.value)},
            'solver':{'name':solver,'backend':'cvxpy/'+solver,
                      'primal_status':primal.status,'dual_status':dual.status,
                      'primal_solve_seconds':primal.solver_stats.solve_time,
                      'dual_solve_seconds':dual.solver_stats.solve_time,
                      'canonicalization_seconds_both':canonical_seconds,
                      'canonicalization_tracemalloc_peak_bytes':peak,
                      'peak_process_rss_mib_before':before,
                      'peak_process_rss_mib_after':_rss_mib(),
                      'canonical_primal_A_shape':list(pdat['A'].shape),
                      'canonical_dual_A_shape':list(ddat['A'].shape),
                      'n_psd_blocks_primal':2,'n_psd_blocks_dual':2,
                      'n_real_scalar_variables_primal':272,
                      'n_real_scalar_variables_dual':68,
                      'n_causal_equality_entries_hermitian':68,
                      'rss_warning':'ru_maxrss is a process cumulative high-water mark; Python tracemalloc misses native allocations'}}


def verify_serialized(doc):
    if doc.get('schema_version')!=SCHEMA or doc.get('scope')!=SCOPE or not doc.get('solver_executed'):
        raise ValueError('Incorrect one-slot comb report schema/scope/provenance')
    if doc.get('analytic_certificate')!=exact_one_slot_comb_witness():
        raise ValueError('Exact analytic one-slot comb certificate was altered')
    if not doc.get('solver',{}).get('backend','').startswith('cvxpy/'):
        raise ValueError('Incorrect conic solver provenance')
    v=doc['witnesses']
    witness=[_deserialize_complex(v[name],shape) for name,shape in (
        ('w',(16,16)),('w1',(4,4)),('dual_x',(8,8)),('dual_y',(2,2)))]
    result=check_numeric(*witness)
    if not result['valid_numeric']:
        raise ValueError('Numerically invalid comb witness')
    claimed=doc['verification']
    for attr in ('primal','dual','duality_gap'):
        if abs(float(claimed[attr])-result[attr])>1e-10:
            raise ValueError('Tampered numerical objective')
    return result
