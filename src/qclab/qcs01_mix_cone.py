"""Numerical MIX cone primitives, with an explicit global trace budget.

Uses twice-spin keys (j2) in the causal maps and terminal block dictionaries.
No optimizer or rigorous feasibility claim. For n_slots=4 the six order
components have the same chronological causal map, but distinct links.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import eigh
from .qcs01_su2_fo4_causal import causal_map, causal_rhs, causal_adjoint, hs, zero, paths
from .qcs01_fo4_preflight import ORDER_TYPES


def trace_budget(n_slots=4):
    if n_slots not in (1,2,4):
        raise ValueError("Expected 1, 2 or 4 slots")
    return 4 * 2**n_slots


def terminal_blocks(blocks, *, n_slots=4):
    trace_budget(n_slots)
    sizes = {j:4*len(p) for j,p in paths(2*n_slots+2).items()}
    if set(blocks) != set(sizes):
        raise ValueError("Invalid terminal sectors")
    result = {}
    for j,d in sizes.items():
        v = np.asarray(blocks[j], complex)
        if v.shape != (d,d) or not np.isfinite(v).all():
            raise ValueError("Invalid terminal block")
        if np.linalg.norm(v-v.conj().T,"fro") > 1e-9:
            raise ValueError("Non-Hermitian terminal block")
        result[j] = v
    return result


def physical_trace(blocks, *, n_slots=4):
    x = terminal_blocks(blocks,n_slots=n_slots)
    return float(sum((j+1)*np.trace(v).real for j,v in x.items()))


def homogeneous_causal_map(blocks, *, n_slots=4):
    """D(X)=C(X)-T(X)b_c/T0; valid on subnormalized branches."""
    p = physical_trace(blocks,n_slots=n_slots)/trace_budget(n_slots)
    a = causal_map(blocks,n_slots=n_slots)
    b = causal_rhs(n_slots=n_slots)
    return tuple({j:v-p*b[i][j] for j,v in stage.items()}
                 for i,stage in enumerate(a))


def homogeneous_causal_adjoint(duals, *, n_slots=4):
    """D* in unweighted real Frobenius coordinates, twice-spin keys."""
    a = causal_adjoint(duals,n_slots=n_slots)
    b = causal_rhs(n_slots=n_slots)
    correction = sum(hs(y,v).real for y,v in zip(duals,b))/trace_budget(n_slots)
    return {j:(v+v.conj().T)/2-correction*(j+1)*np.eye(v.shape[0])
            for j,v in a.items()}


def mix_trace_audit(blocks, *, tol=1e-8):
    """Numerical PSD/global trace audit, not exact feasibility."""
    if set(blocks) != set(ORDER_TYPES):
        raise ValueError("Expected all six orders")
    tr = {}; mineig = float("inf"); hermerr = 0.
    for order in ORDER_TYPES:
        x = terminal_blocks(blocks[order])
        tr[order] = physical_trace(x)
        for v in x.values():
            hermerr = max(hermerr,float(np.linalg.norm(v-v.conj().T,"fro")))
            mineig = min(mineig,float(np.linalg.eigvalsh((v+v.conj().T)/2).min()))
    total = sum(tr.values())
    return {"trace":total,"branch_weights":{o:t/64 for o,t in tr.items()},
            "min_eigenvalue":mineig,"hermiticity_error":hermerr,
            "valid_numeric":bool(abs(total-64)<=tol and mineig>=-tol and
                                 hermerr<=tol and min(tr.values())>=-tol),
            "rigorous_certificate":False}


def global_spectral_floor(slacks, *, trace=64.):
    """Support minimum over arbitrary labelled weighted PSD sectors.

    slacks[order][j2] are finite Hermitian square matrices. The oracle
    may use smaller blocks for dense fixtures; the full MIX caller must
    provide all six physical layouts. One atom spends the entire budget.
    """
    if not np.isfinite(trace) or trace<=0 or not slacks:
        raise ValueError("Expected positive trace and nonempty branches")
    best = None; floors = {}
    for order,blocks in sorted(slacks.items()):
        if not blocks:
            raise ValueError("Empty branch")
        floors[order] = {}
        for j,x in sorted(blocks.items()):
            v = np.asarray(x,complex)
            if type(j) is not int or j<0 or v.ndim!=2 or v.shape[0]!=v.shape[1] or not v.size or not np.isfinite(v).all():
                raise ValueError("Invalid slack sector")
            if np.linalg.norm(v-v.conj().T,"fro")>1e-9:
                raise ValueError("Non-Hermitian slack")
            vals,vecs = eigh((v+v.conj().T)/(2*(j+1)),subset_by_index=[0,0],check_finite=False)
            f = float(vals[0]); floors[order][j] = f
            if best is None or f<best[0]:
                best = (f,order,j,vecs[:,0])
    f,order,j,v = best
    atom = {o:{k:np.zeros_like(x,dtype=complex) for k,x in b.items()} for o,b in slacks.items()}
    atom[order][j] = trace/(j+1)*np.outer(v,v.conj())
    return f,floors,atom


def mix_spectral_floor(slacks):
    """Full 36-sector numeric oracle with a strict physical layout."""
    if set(slacks)!=set(ORDER_TYPES):
        raise ValueError("Expected all six orders")
    return global_spectral_floor({o:terminal_blocks(slacks[o]) for o in ORDER_TYPES})


def uniform_bypass():
    """A normalized mixture of six valid bypass combs, not a switch solution."""
    from .qcs01_su2_reduced import coherent_control_bypass_blocks
    x = coherent_control_bypass_blocks(4)
    return {o:{2*j:v.copy()/6 for j,v in x.items()} for o in ORDER_TYPES}
