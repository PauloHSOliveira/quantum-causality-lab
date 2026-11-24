"""S6.2: prefix-eliminated QC-CC causal map and coordinate adjoint.

Chronological type histories; twice-spin keys. E is LINEAR, root RHS
is I_P; all other RHS families are zero. No per-leaf normalization.
No dense four-slot terminal, solver or rigorous feasibility claim.
"""
import numpy as np
from .qcs01_qccc_tree import histories,children
from .qcs01_su2_fo4_causal import (
    zero,add,scale,hs,trace_last,trace_last_adjoint,
    append_identity,append_identity_adjoint,
)


def _keys(x,expected):
    if not isinstance(x,dict) or set(x)!=set(expected):
        raise ValueError("Unexpected history inventory")


def _family(x,n,c):
    template=zero(n,c)
    _keys(x,template)
    for j,v in x.items():
        v=np.asarray(v)
        if v.shape!=template[j].shape or not np.isfinite(v).all():
            raise ValueError("Invalid sector shape or entries")
        if np.linalg.norm(v-v.conj().T)>1e-9:
            raise ValueError("Expected Hermitian sector")
    return x


def rhs(a=2,b=2):
    levels=histories(a,b)
    ret={h:zero(2*k+1,1) for k,level in enumerate(levels) for h in level}
    ret[""][1]=np.eye(2,dtype=complex)
    return ret


def recover_prefixes(w,a=2,b=2):
    levels=histories(a,b)
    n=a+b
    _keys(w,levels[-1])
    s={};r={}
    for k in range(n,0,-1):
        for h in levels[k]:
            if k==n:
                s[h]=trace_last(_family(w[h],2*n+2,2),2*n+2,2,trace_control=True)
            else:
                s[h]=zero(2*k+1,1)
                for g in children(h,levels):
                    s[h]=add(s[h],trace_last(r[g],2*k+2,1))
            r[h]=scale(trace_last(s[h],2*k+1,1),.5)
    return r,s


def causal_map(w,a=2,b=2):
    levels=histories(a,b)
    r,s=recover_prefixes(w,a,b)
    root=zero(1,1)
    for h in levels[1]:
        root=add(root,trace_last(r[h],2,1))
    result={"":root}
    for k,level in enumerate(levels[1:],1):
        for h in level:
            result[h]=add(s[h],append_identity(r[h],2*k),-1.)
    return result


def residual(w,a=2,b=2):
    out=causal_map(w,a,b)
    out[""]=add(out[""],rhs(a,b)[""],-1.)
    return out


def causal_adjoint(y,a=2,b=2):
    levels=histories(a,b)
    n=a+b
    _keys(y,[h for level in levels for h in level])
    for k,level in enumerate(levels):
        for h in level:_family(y[h],2*k+1,1)
    # Reverse the bottom-up prefix recovery, visiting root to leaves.
    gs={"":y[""]}
    result={}
    for k,level in enumerate(levels[1:],1):
        for h in level:
            gr=add(trace_last_adjoint(gs[h[:-1]],2*k,1),
                   append_identity_adjoint(y[h],2*k),-1.)
            gs[h]=add(y[h],scale(trace_last_adjoint(gr,2*k+1,1),.5))
            if k==n:
                result[h]=trace_last_adjoint(gs[h],2*n+2,2,trace_control=True)
    return result


def pairing(x,y):
    _keys(x,y)
    return float(sum(hs(x[h],y[h]).real for h in x))


def physical_trace(w):
    return float(sum((j+1)*np.trace(v).real for blocks in w.values() for j,v in blocks.items()))


def residual_norms(w,a=2,b=2):
    return {h:float(np.sqrt(sum(np.vdot(v,v).real for v in s.values())))
            for h,s in residual(w,a,b).items()}
