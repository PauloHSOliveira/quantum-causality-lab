"""Optional numerical comparison; never a proof and not required by tests."""
from __future__ import annotations
import numpy as np


def solve_small_diamond_cvxpy(delta, *, solver='CLARABEL'):
    """Solve a two-qubit-channel half-diamond SDP numerically if CVXPY exists.

    The returned status is always UNVERIFIED_NUMERIC; exact certificates
    must be checked separately with qclab.certification.
    """
    try:
        import cvxpy as cp
    except ImportError as exc:
        raise RuntimeError('CVXPY is optional and unavailable in this environment') from exc
    delta=np.asarray(delta,dtype=np.complex128)
    if delta.shape!=(4,4) or not np.allclose(delta,delta.conj().T):
        raise ValueError('Expected Hermitian 4x4 Choi difference')
    rho=cp.Variable((2,2),hermitian=True)
    x=cp.Variable((4,4),hermitian=True)
    constraints=[rho>>0,cp.trace(rho)==1,x>>0,cp.kron(rho,np.eye(2))-x>>0]
    problem=cp.Problem(cp.Maximize(cp.real(cp.trace(delta@x))),constraints)
    value=problem.solve(solver=solver)
    return {'value':None if value is None else float(value),'solver_status':str(problem.status),
            'solver':solver,'evidence':'UNVERIFIED_NUMERIC'}
