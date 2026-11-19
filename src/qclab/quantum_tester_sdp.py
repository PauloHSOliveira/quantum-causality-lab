"""Small *quantum* SDP pilots: coherent binary-state discrimination testers.

Two hypotheses are replacement channels: Phi_h(X) = Tr(X) rho_h.
One or two ordered queries produce rho_h^{tensor n}. Optimization is over
an arbitrary Hermitian two-outcome POVM, 0 <= M <= I, including coherences.
This is a restricted fixed-order strategy (not a full comb SDP and not QCS-01).

The optional CVXPY backend invokes a conic SDP solver. The local HiGHS
backend solves outer LP approximations to the PSD cone using eigenvector cuts
and numerically repairs its witnesses. Neither backend gives a rigorous proof
without independent certified-arithmetic verification.
"""
from __future__ import annotations
from fractions import Fraction as F
import importlib.util
import time
import resource
import sys
import numpy as np
from .certification import matrix as exact_matrix, eye, scale, sub, trace, inner, psd_exact
from .quantum_cutting_plane import solve_psd_by_lp_cuts as _solve_cutting_plane

SCHEMA = "QCL-S4-QUANTUM-TESTER-1"
SCOPE = "REPLACEMENT_CHANNEL_FIXED_ORDER_POVM; NOT_FULL_FO_COMB; NOT_QUANTUM_SWITCH; NOT_QCS01"


def rational_states():
    """Noncommuting qubit states, positive definite with exact rational entries."""
    a = exact_matrix([["4/5", "0"], ["0", "1/5"]])
    b = exact_matrix([["1/2", "2/5"], ["2/5", "1/2"]])
    assert psd_exact(a) and psd_exact(b) and trace(a) == trace(b) == 1
    return a, b


def problem_states(slots: int):
    if slots not in (1, 2):
        raise ValueError("Pilot supports only 1 or 2 queries")
    a, b = rational_states()
    rho0 = np.array([[float(v) for v in row] for row in a], dtype=np.complex128)
    rho1 = np.array([[float(v) for v in row] for row in b], dtype=np.complex128)
    if slots == 2:
        rho0, rho1 = np.kron(rho0, rho0), np.kron(rho1, rho1)
    return rho0, rho1


def matrix_from_real_params(x, dim):
    """Real d^2 parameters -> fully general complex Hermitian d x d."""
    x = np.asarray(x, dtype=float)
    if x.shape != (dim * dim,) or not np.all(np.isfinite(x)):
        raise ValueError("Expected d^2 finite real Hermitian parameters")
    a = np.diag(x[:dim].astype(np.complex128))
    cursor = dim
    for i in range(dim):
        for j in range(i + 1, dim):
            a[i, j] = x[cursor] + 1j * x[cursor + 1]
            a[j, i] = x[cursor] - 1j * x[cursor + 1]
            cursor += 2
    assert cursor == len(x)
    return a


def real_params_from_matrix(a):
    a = np.asarray(a, dtype=np.complex128)
    if a.ndim != 2 or a.shape[0] != a.shape[1]:
        raise ValueError("Square matrix required")
    if not np.allclose(a, a.conj().T, atol=1e-11, rtol=0):
        raise ValueError("Hermitian matrix required")
    d = a.shape[0]
    return np.array([a[i, i].real for i in range(d)] +
                    [v for i in range(d) for j in range(i+1,d)
                     for v in (a[i,j].real, a[i,j].imag)], dtype=float)


def helstrom_reference(rho0, rho1):
    """Independent spectral solution, used only as an external check."""
    d = rho0.shape[0]
    delta = rho0 - rho1
    values, vecs = np.linalg.eigh(delta)
    m = (vecs[:,values>1e-10] @ vecs[:,values>1e-10].conj().T)
    # For equal priors, the dual minimizer is Y=rho1/2 + (rho0-rho1)_+/2.
    delta_positive = (vecs * np.maximum(values,0)) @ vecs.conj().T
    y = rho1/2 + delta_positive/2
    optimum = .5 + .25 * float(np.sum(np.abs(values)))
    # Commuting/diagonal measurement upper value is a separate restricted LP.
    diagonal_optimum = .5 + .25 * float(np.sum(np.abs(np.diag(delta).real)))
    return m, y, optimum, diagonal_optimum


def evaluate_witness(rho0, rho1, m, y, *, tol=2e-6):
    """Independently recompute PSD slacks/objectives, no solver status accepted."""
    m, y = np.asarray(m,complex),np.asarray(y,complex)
    d = rho0.shape[0]
    if m.shape != (d,d) or y.shape != (d,d) or not (np.all(np.isfinite(m)) and np.all(np.isfinite(y))):
        raise ValueError("Invalid witness dimensions or nonfinite entries")
    i = np.eye(d)
    slacks = {"povm_m":m,"povm_i_minus_m":i-m,
              "dual_y_minus_rho0_half":y-rho0/2,
              "dual_y_minus_rho1_half":y-rho1/2}
    hermiticity = max(float(np.linalg.norm(v-v.conj().T,ord='fro')) for v in slacks.values())
    smallest = {k:float(np.linalg.eigvalsh((v+v.conj().T)/2)[0]) for k,v in slacks.items()}
    primal = float((np.trace(m@rho0)+np.trace((i-m)@rho1)).real/2)
    dual = float(np.trace(y).real)
    gap = dual-primal
    valid = hermiticity <= tol and min(smallest.values())>=-tol and gap>=-tol and gap<=tol
    return {
        "valid_numeric":bool(valid),"numeric_not_a_certificate":True,
        "primal_success":primal,"dual_upper":dual,"duality_gap":gap,
        "max_hermiticity_error":hermiticity,"min_psd_eigenvalues":smallest,
        "tolerance":tol,
    }


def _peak_rss_mib():
    size = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return size/(1024**2) if sys.platform=="darwin" else size/1024


def _solve_cvxpy(rho0,rho1,*,solver="CLARABEL"):
    if importlib.util.find_spec("cvxpy") is None:
        raise RuntimeError("CVXPY_MISSING: install pip install -e '.[sdp]' outside this environment")
    import cvxpy as cp
    if solver not in cp.installed_solvers():
        raise RuntimeError(f"CONIC_SOLVER_MISSING: {solver} not in {cp.installed_solvers()}")
    d = rho0.shape[0]
    identity=np.eye(d)
    m=cp.Variable((d,d), hermitian=True)
    y=cp.Variable((d,d), hermitian=True)
    primal=cp.Problem(cp.Maximize(.5*cp.real(cp.trace(m@rho0))+
                                   .5*cp.real(cp.trace((identity-m)@rho1))),
                      [m>>0,identity-m>>0])
    dual=cp.Problem(cp.Minimize(cp.real(cp.trace(y))),[y-rho0/2>>0,y-rho1/2>>0])
    import tracemalloc
    tracemalloc.start()
    t0=time.perf_counter();rss_before=_peak_rss_mib()
    pd=primal.get_problem_data(solver)
    dd=dual.get_problem_data(solver)
    _,peak=tracemalloc.get_traced_memory()
    tracemalloc.stop()
    canonical_seconds=time.perf_counter()-t0
    primal.solve(solver=solver,verbose=False)
    dual.solve(solver=solver,verbose=False)
    if primal.status not in ("optimal","optimal_inaccurate") or dual.status not in ("optimal","optimal_inaccurate"):
        raise RuntimeError(f"CVXPY primal/dual not solved: {primal.status}, {dual.status}")
    return np.array(m.value),np.array(y.value),{
        "backend":"cvxpy/"+solver,"solver_family":"CONIC_SDP",
        "is_actual_conic_sdp_solver":True,"primal_status":primal.status,"dual_status":dual.status,
        "primal_solve_seconds":primal.solver_stats.solve_time,"dual_solve_seconds":dual.solver_stats.solve_time,
        "canonicalization_seconds_both":canonical_seconds,
        "canonicalization_python_tracemalloc_peak_bytes":peak,
        "peak_process_rss_mib_before":rss_before,
        "peak_process_rss_mib_after":_peak_rss_mib(),
        "memory_warning":"tracemalloc misses native allocations; ru_maxrss process cumulative",
        "canonical_primal_A_shape":list(pd[0]["A"].shape) if "A" in pd[0] else None,
        "canonical_dual_A_shape":list(dd[0]["A"].shape) if "A" in dd[0] else None,
    }


def run_quantum_tester(slots:int, *,backend="cutting_plane",solver="CLARABEL"):
    rho0,rho1=problem_states(slots)
    if backend=="cutting_plane":
        m,y,details=_solve_cutting_plane(rho0,rho1)
    elif backend=="cvxpy":
        m,y,details=_solve_cvxpy(rho0,rho1,solver=solver)
    else:
        raise ValueError("backend must be cutting_plane or cvxpy")
    verification=evaluate_witness(rho0,rho1,m,y)
    ref_m,ref_y,opt,diag=helstrom_reference(rho0,rho1)
    if not verification["valid_numeric"] or abs(verification["primal_success"]-opt)>2e-6:
        raise RuntimeError("Numeric result inconsistent with independently derived Helstrom reference")
    return {
        "schema_version":SCHEMA,"scope":SCOPE,"slots":slots,
        "problem":"Equal-prior discrimination of two replacement channels with fixed input and joint final POVM",
        "d_output":rho0.shape[0],"n_real_scalar_variables":2*rho0.shape[0]**2,
        "n_psd_blocks":4,"psd_block_dimensions":[rho0.shape[0]]*4,
        "n_equality_constraints":0,"solver":details,"verification":verification,
        "reference":{"helstrom_success_numeric":opt,"computational_diagonal_povm_optimum":diag,
                     "coherence_advantage":opt-diag,
                     "method":"Eigenvalue trace norm; independent of optimization result"},
        "witnesses":{"povm_m_real":m.real.tolist(),"povm_m_imag":m.imag.tolist(),
                     "dual_y_real":y.real.tolist(),"dual_y_imag":y.imag.tolist()},
        "status":"NUMERIC_NOT_CERTIFIED",
    }


def exact_one_slot_witness():
    """Rational non-diagonal optimum of the 1-slot SDP, certified without solver."""
    rho0,rho1=rational_states()
    m=exact_matrix([["4/5","-2/5"],["-2/5","1/5"]])
    y=exact_matrix([["9/20","1/10"],["1/10","3/10"]])
    half0=scale(F(1,2),rho0)
    half1=scale(F(1,2),rho1)
    checks={"m_psd":psd_exact(m),"i_minus_m_psd":psd_exact(sub(eye(2),m)),
            "y_minus_rho0_half_psd":psd_exact(sub(y,half0)),
            "y_minus_rho1_half_psd":psd_exact(sub(y,half1))}
    p=inner(half0,m)+inner(half1,sub(eye(2),m))
    d=trace(y)
    if not all(checks.values()) or p!=d or p!=F(3,4) or m[0][1]==0:
        raise AssertionError("Exact coherent Helstrom witness invalid")
    return {"evidence_level":"VERIFIED_EXACT_RATIONAL_1SLOT","scope":SCOPE,
            "rho0":[list(map(str,row)) for row in rho0],
            "rho1":[list(map(str,row)) for row in rho1],
            "primal_m":[list(map(str,row)) for row in m],
            "dual_y":[list(map(str,row)) for row in y],
            "checks":checks,"primal_objective":str(p),"dual_objective":str(d),
            "duality_gap":"0","restricted_diagonal_optimum":"13/20",
            "strict_coherence_advantage":"1/10"}


def verify_exact_serialized(doc):
    """Independent exact rational certificate: recompute every PSD and objective."""
    if doc.get("evidence_level")!="VERIFIED_EXACT_RATIONAL_1SLOT" or doc.get("scope")!=SCOPE:
        raise ValueError("Wrong scope or evidence level")
    a,b=rational_states()
    if exact_matrix(doc["rho0"])!=a or exact_matrix(doc["rho1"])!=b:
        raise ValueError("State parameters modified")
    m=exact_matrix(doc["primal_m"])
    y=exact_matrix(doc["dual_y"])
    checks={"m_psd":psd_exact(m),"i_minus_m_psd":psd_exact(sub(eye(2),m)),
            "y_minus_rho0_half_psd":psd_exact(sub(y,scale(F(1,2),a))),
            "y_minus_rho1_half_psd":psd_exact(sub(y,scale(F(1,2),b)))}
    if not all(checks.values()):
        raise ValueError("Exact witness altered or PSD violation")
    p=inner(scale(F(1,2),a),m)+inner(scale(F(1,2),b),sub(eye(2),m))
    d=trace(y)
    delta=sub(a,b)
    diag=F(1,2)+sum((abs(delta[i][i]) for i in range(2)),F(0))/4
    diff=p-diag
    if p != d or p != F(3,4) or m[0][1]==0:
        raise ValueError("Exact witness altered: primal-dual optimum or coherence")
    expected={"primal_objective":str(p),"dual_objective":str(d),
              "duality_gap":str(d-p),"checks":checks,
              "restricted_diagonal_optimum":str(diag),"strict_coherence_advantage":str(diff)}
    for field,value in expected.items():
        if doc[field]!=value:
            raise ValueError("Exact witness altered: "+field)
    return {"valid_exact":True,"optimum":str(p),"coherence_advantage":str(diff)}


def verify_numeric_serialized(doc,*,tol=2e-6):
    """Read serialized witnesses and reconstruct physical model; NO solver calls."""
    if doc.get("schema_version")!=SCHEMA or doc.get("scope")!=SCOPE:
        raise ValueError("Wrong schema/scope")
    rho0,rho1=problem_states(doc["slots"])
    if doc.get("n_real_scalar_variables")!=2*rho0.shape[0]**2:
        raise ValueError("Invalid variable count")
    if doc.get("n_psd_blocks")!=4 or doc.get("psd_block_dimensions")!=[rho0.shape[0]]*4:
        raise ValueError("Invalid PSD cone dimensions")
    if doc.get("n_equality_constraints")!=0 or doc.get("status")!="NUMERIC_NOT_CERTIFIED":
        raise ValueError("Invalid mathematical status or eliminated equality count")
    solver=doc["solver"]
    if solver["backend"]=="HiGHS/eigenvector-cutting-plane":
        if solver["is_actual_conic_sdp_solver"] or solver.get("conic_canonicalization_observed"):
            raise ValueError("Nonconic outer-approximation mislabeled")
    elif solver["backend"] in ("cvxpy/CLARABEL","cvxpy/SCS"):
        if not solver["is_actual_conic_sdp_solver"]:
            raise ValueError("Conic solver mislabeled")
    else:
        raise ValueError("Unrecognized optimization backend")
    w=doc["witnesses"]
    m=np.array(w["povm_m_real"])+1j*np.array(w["povm_m_imag"])
    y=np.array(w["dual_y_real"])+1j*np.array(w["dual_y_imag"])
    v=evaluate_witness(rho0,rho1,m,y,tol=tol)
    if not v["valid_numeric"]:
        raise ValueError("Primal/dual witness invalid under numeric tolerances")
    _,_,opt,diag=helstrom_reference(rho0,rho1)
    if abs(v["primal_success"]-opt)>tol or abs(v["dual_upper"]-opt)>tol:
        raise ValueError("Optimum inconsistent with independent analytic reference")
    ref=doc.get("reference",{})
    for key,expected in {"helstrom_success_numeric":opt,
                         "computational_diagonal_povm_optimum":diag,
                         "coherence_advantage":opt-diag}.items():
        if abs(ref[key]-expected)>1e-11:
            raise ValueError("Reference result was tampered: "+key)
    record=doc.get("verification",{})
    for key in ("primal_success","dual_upper","duality_gap"):
        if abs(record[key]-v[key])>1e-11:
            raise ValueError("Reported numerical result differs: "+key)
    if record.get("valid_numeric") is not True or record.get("numeric_not_a_certificate") is not True:
        raise ValueError("Incorrect evidence classification")
    return {"valid_numeric":True,"not_mathematical_certification":True,
            "rechecked_primal":v["primal_success"],"rechecked_dual":v["dual_upper"],
            "independent_helstrom":opt,"diagonal_only":diag}
