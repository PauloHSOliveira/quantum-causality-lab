"""Diamond-distance contract for finite-dimensional CPTP channels.

General diamond norm requires a validated semidefinite program. An optional
CVXPY backend is supplied; no result can be called a verified certificate from
solver status alone. The optional dependency is not required by core tests.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .channels import Choi, is_cptp


@dataclass(frozen=True)
class DiamondEstimate:
    half_diamond: float
    solver_status: str
    solver: str
    evidence: str = 'UNVERIFIED_NUMERIC'


def diamond_distance_half(a: Choi, b: Choi, *, solver: str = 'CLARABEL') -> DiamondEstimate:
    """Numerical SDP for half diamond norm of CPTP-channel difference.

    Objective max Tr[(J_a-J_b)W], 0 <= W <= rho⊗I_out, rho>=0, Tr rho=1.
    For trace-annihilating channel differences, this equals half the diamond
    norm. Never promote this solver output to a rigorous certificate.
    """
    if not isinstance(a, Choi) or not isinstance(b, Choi):
        raise TypeError('Both arguments must carry labeled Choi metadata')
    if (a.d_in, a.d_out) != (b.d_in, b.d_out):
        raise ValueError('Channel dimensions must match')
    if not is_cptp(a) or not is_cptp(b):
        raise ValueError('Half diamond distance requires CPTP channels')
    try:
        import cvxpy as cp
    except ImportError as exc:
        raise RuntimeError("Optional SDP backend missing: install '.[sdp]' to estimate diamond distance") from exc
    d_in, d_out = a.d_in, a.d_out
    rho = cp.Variable((d_in,d_in), hermitian=True)
    w = cp.Variable((d_in*d_out,d_in*d_out), hermitian=True)
    top = cp.kron(rho, np.eye(d_out))
    delta = (a.data-b.data + (a.data-b.data).conj().T)/2
    problem = cp.Problem(cp.Maximize(cp.real(cp.trace(delta @ w))), [
        rho >> 0, cp.trace(rho) == 1, w >> 0, top-w >> 0
    ])
    value = problem.solve(solver=solver)
    if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or value is None:
        raise RuntimeError(f'Diamond SDP inconclusive: {problem.status}')
    return DiamondEstimate(half_diamond=float(np.clip(value,0,1)),
                           solver_status=str(problem.status), solver=solver)


def half_diamond_unitary_vs_depolarizing(d: int = 2) -> float:
    """Exact analytic reference value (d^2-1)/d^2, returned as float."""
    if not isinstance(d, int) or d < 2:
        raise ValueError('Hilbert dimension must be at least 2')
    return 1-1/(d*d)
