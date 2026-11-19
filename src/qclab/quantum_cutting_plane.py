"""Tiny Hermitian SDP outer approximations using LP and PSD eigenvector cuts.

This is a numerical pilot, NOT an independently certified conic solver.
"""
from __future__ import annotations
import sys
import time
import resource
import numpy as np


def _peak_rss_mib():
    value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value/(1024**2) if sys.platform=='darwin' else value/1024


def ray_coefficient(v):
    """Represent the real linear functional v^* H(x) v in d^2 parameters."""
    d=v.size
    out=[float(abs(v[j])**2) for j in range(d)]
    for i in range(d):
        for j in range(i+1,d):
            z=np.conj(v[i])*v[j]
            out.extend([2*float(z.real),-2*float(z.imag)])
    return np.asarray(out,dtype=float)


def solve_psd_by_lp_cuts(rho0,rho1,*,max_rounds=400,gap_tolerance=2e-7):
    """Optimize complete Hermitian effects and dual witness via LP eigen-cuts.

    Relaxation to finitely many rays is tightened until repaired primal and
    dual witnesses have a small *numerical* gap. PSD validity is not certified.
    """
    from scipy.optimize import linprog
    from .quantum_tester_sdp import matrix_from_real_params,real_params_from_matrix
    d=rho0.shape[0];n=d*d
    identity=np.eye(d,dtype=np.complex128)
    delta=rho0-rho1
    # Bounds implied by the two quantum POVM constraints (primal). For dual
    # a feasible trace-one point exists; a trace-minimizing PSD matrix then
    # has diagonal <=1 and abs(offdiagonals)<=1, so these bounds are safe.
    bounds=[(0,1)]*d+[(-1,1)]*(n-d)
    obj=np.array([.5*float(np.trace(matrix_from_real_params(np.eye(n)[j],d)@delta).real)
                  for j in range(n)])
    dual_obj=np.r_[np.ones(d),np.zeros(n-d)]
    primal_rows=[];primal_rhs=[];dual_rows=[];dual_rhs=[]
    t0=time.perf_counter();rss0=_peak_rss_mib()
    for k in range(max_rounds):
        primal_lp=linprog(-obj,A_ub=np.asarray(primal_rows) if primal_rows else None,
                         b_ub=np.asarray(primal_rhs) if primal_rhs else None,
                         bounds=bounds,method='highs')
        dual_lp=linprog(dual_obj,A_ub=np.asarray(dual_rows) if dual_rows else None,
                       b_ub=np.asarray(dual_rhs) if dual_rhs else None,
                       bounds=bounds,method='highs')
        if not (primal_lp.success and dual_lp.success):
            raise RuntimeError('HiGHS cut LP failed: '+str(primal_lp.message)+' / '+str(dual_lp.message))
        raw_m=matrix_from_real_params(primal_lp.x,d)
        raw_y=matrix_from_real_params(dual_lp.x,d)
        violation_p=0.;violation_d=0.
        for block,sign in ((raw_m,1),(identity-raw_m,-1)):
            eigenvalues,eigenvectors=np.linalg.eigh(block)
            for j,ev in enumerate(eigenvalues):
                if ev < -1e-9:
                    row=ray_coefficient(eigenvectors[:,j])
                    primal_rows.append(((-row) if sign==1 else row).tolist())
                    primal_rhs.append(0. if sign==1 else 1.)
                    violation_p=max(violation_p,-float(ev))
        for target in (rho0/2,rho1/2):
            eigenvalues,eigenvectors=np.linalg.eigh(raw_y-target)
            for j,ev in enumerate(eigenvalues):
                if ev < -1e-9:
                    e=eigenvectors[:,j]
                    dual_rows.append((-ray_coefficient(e)).tolist())
                    dual_rhs.append(-float(np.vdot(e,target@e).real))
                    violation_d=max(violation_d,-float(ev))
        # Repair witnesses explicitly. This is NUMERIC PSD, not interval PSD.
        evals,evec=np.linalg.eigh(raw_m)
        m=(evec*np.clip(evals,0,1))@evec.conj().T
        positive_shift=max(0.,-float(np.linalg.eigvalsh(raw_y-rho0/2)[0]),
                             -float(np.linalg.eigvalsh(raw_y-rho1/2)[0]))
        y=raw_y+(positive_shift+1e-11)*identity
        primal=.5+.5*float(np.trace(m@delta).real)
        dual=float(np.trace(y).real)
        gap=dual-primal
        if -1e-8 <= gap <= gap_tolerance:
            return m,y,{
                'backend':'HiGHS/eigenvector-cutting-plane',
                'solver_family':'SEMIDEFINITE_OUTER_APPROXIMATION_BY_LINEAR_PROGRAMMING',
                'is_actual_conic_sdp_solver':False,
                'solves_small_psd_problem_numerically':True,
                'lp_calls':2*(k+1),'cutting_plane_rounds':k+1,
                'primal_eigen_cuts':len(primal_rows),'dual_eigen_cuts':len(dual_rows),
                'last_primal_raw_eigen_violation':violation_p,
                'last_dual_raw_eigen_violation':violation_d,
                'gap_tolerance':gap_tolerance,
                'elapsed_seconds':time.perf_counter()-t0,
                'peak_process_rss_mib_before':rss0,
                'peak_process_rss_mib_after':_peak_rss_mib(),
                'memory_warning':'ru_maxrss is process cumulative; no CVXPY canonicalization measured',
                'conic_canonicalization_observed':False,
            }
    raise RuntimeError(f'LP eigen-cut pilot failed to converge in {max_rounds} rounds')
