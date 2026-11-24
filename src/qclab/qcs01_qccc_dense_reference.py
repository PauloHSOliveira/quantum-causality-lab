"""Small physical-basis reference for adaptive flows (at most 3 slots).

Independent of Schur trace/identity maps. Dense four-slot allocation
is explicitly forbidden. Chronological axes and unnormalized Choi.
"""
import numpy as np
from .qcs01_qccc_tree import histories,children


def _validate(budget):
    a,b=budget
    levels=histories(a,b)
    if a+b>3:raise MemoryError("Dense four-slot reference forbidden")
    return levels


def _trace_last(x,d):
    n=x.shape[0]//d
    return np.trace(x.reshape(n,d,n,d),axis1=1,axis2=3)


def _check(x,expected,d):
    if set(x)!=set(expected):raise ValueError("Unexpected history inventory")
    if any(np.asarray(v).shape!=(d,d) or not np.isfinite(v).all() for v in x.values()):
        raise ValueError("Invalid dense family")


def recover(w,a=1,b=1):
    levels=_validate((a,b));n=a+b
    _check(w,levels[-1],16*4**n)
    r={}
    for k in range(n,0,-1):
        for h in levels[k]:
            if k==n:
                s=_trace_last(w[h],4)
            else:
                s=sum(_trace_last(r[g],2) for g in children(h,levels))
            r[h]=_trace_last(s,2)/2
    return r


def explicit_residual(w,r,a=1,b=1):
    """Evaluate explicit physical flow without calling reduced operators."""
    levels=_validate((a,b));n=a+b
    _check(w,levels[-1],16*4**n)
    if set(r)!={h for level in levels[1:] for h in level}:
        raise ValueError("Unexpected prefix inventory")
    for k in range(1,n+1):
        _check({h:r[h] for h in levels[k]},levels[k],2*4**k)
    out={"":sum(_trace_last(r[h],2) for h in levels[1])-np.eye(4)}
    for k in range(1,n+1):
        for h in levels[k]:
            s=(_trace_last(w[h],4) if k==n else
               sum(_trace_last(r[g],2) for g in children(h,levels)))
            out[h]=s-np.kron(r[h],np.eye(2))
    return out


def residual(w,a=1,b=1):
    return explicit_residual(w,recover(w,a,b),a,b)
