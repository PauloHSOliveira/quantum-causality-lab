"""S5.3: cached six-order MIX linear map and real-coordinate adjoint.

No optimizer. The output target appears once, not once per order.
Terminal keys are twice-spin; the existing FO link uses integer spin.
The cache budget bounds coefficient payload, not process RSS.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
from pathlib import Path
import numpy as np
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_fo4_orbit_system import make_system, capacity
from .qcs01_fo4_fw import pair_selection
from .qcs01_mix_cone import terminal_blocks, homogeneous_causal_map, homogeneous_causal_adjoint
from .qcs01_su2_fo4_causal import hs, causal_rhs

SCHEMA = "QCL-S5-03-MIX-JOINT-OPERATOR-1"


def herm(x):
    return (x+x.conj().T)/2


def cache_capacity(pair_count, cache_limit_mib=384):
    if type(pair_count) is not int or not 1 <= pair_count <= 77:
        raise ValueError("pair_count must be 1..77")
    if type(cache_limit_mib) is not int or not 1 <= cache_limit_mib <= 2048:
        raise ValueError("cache_limit_mib must be 1..2048")
    predicted = len(ORDER_TYPES)*pair_count*capacity()["shared_complex_kernel_bytes_per_pair"]
    return {"pair_count":pair_count,"orders":len(ORDER_TYPES),
            "kernel_payload_bytes":predicted,"cache_limit_mib":cache_limit_mib,
            "within_budget":predicted<=cache_limit_mib*1024**2,
            "hard_rss_limit":False}


def pairing(a,b):
    """Unweighted real HS in the product of causal spaces and one switch space."""
    ac,asw=a;bc,bsw=b
    if set(ac)!=set(ORDER_TYPES) or set(bc)!=set(ORDER_TYPES):
        raise ValueError("Expected six causal families")
    if any(len(ac[o])!=len(bc[o]) for o in ORDER_TYPES):
        raise ValueError("Mismatched causal stages")
    if asw.shape!=bsw.shape:
        raise ValueError("Mismatched switch shapes")
    return float(sum(hs(x,y).real for o in ORDER_TYPES
                     for x,y in zip(ac[o],bc[o]))+np.vdot(asw,bsw).real)


@dataclass(frozen=True)
class MixOperator:
    pairs: tuple
    operators: dict
    target: np.ndarray
    kernel_bytes: int

    def forward(self,blocks):
        if set(blocks)!=set(ORDER_TYPES):
            raise ValueError("Expected all six orders")
        causal={}
        switch=np.zeros_like(self.target)
        for order in ORDER_TYPES:
            x=terminal_blocks(blocks[order])
            causal[order]=homogeneous_causal_map(x)
            spin={j//2:v for j,v in x.items()}
            for i,op in enumerate(self.operators[order]):
                switch[i]+=herm(op.forward(spin))
        return causal,switch

    def rhs(self):
        # Homogeneous causal equalities have zero RHS per branch.
        return ({o:tuple({j:np.zeros_like(v) for j,v in s.items()}
                         for s in causal_rhs()) for o in ORDER_TYPES},self.target)

    def residual(self,blocks):
        causal,switch=self.forward(blocks)
        return causal,switch-self.target

    def adjoint(self,duals):
        causal,switch=duals
        if set(causal)!=set(ORDER_TYPES):
            raise ValueError("Expected six causal multiplier families")
        switch=np.asarray(switch,complex)
        if switch.shape!=self.target.shape or not np.isfinite(switch).all():
            raise ValueError("Invalid shared switch multiplier")
        if any(np.linalg.norm(v-v.conj().T,"fro")>1e-9 for v in switch):
            raise ValueError("Expected Hermitian switch multipliers")
        result={}
        for o in ORDER_TYPES:
            a=homogeneous_causal_adjoint(causal[o])
            for op,y in zip(self.operators[o],switch):
                for j,v in op.adjoint(y).items():
                    a[2*j]+=herm(v)
            result[o]=a
        return result


def build_mix_operator(root:Path, *, pair_count=8, cache_limit_mib=384):
    cap=cache_capacity(pair_count,cache_limit_mib)
    if not cap["within_budget"]:
        raise MemoryError("Predicted six-order kernel payload exceeds budget")
    base=make_system(root,order=ORDER_TYPES[0],eta=.5,lam=.5)
    pairs=pair_selection(base,pair_count)
    ops={}
    used=0
    target=None
    for order in ORDER_TYPES:
        system=replace(base,order=order)
        branch=[]
        for pair in pairs:
            op=system.pair_operator(pair)
            used+=sum(v.nbytes for v in op.kernels.values())
            if used>cache_limit_mib*1024**2:
                raise MemoryError("Measured kernel payload exceeds budget")
            branch.append(op)
        ops[order]=tuple(branch)
        t=np.stack([herm(op.target) for op in branch])
        if target is None:
            target=t
        elif not np.array_equal(t,target):
            raise ValueError("Order-dependent switch target")
    target.setflags(write=False)
    return MixOperator(pairs,ops,target,used)
