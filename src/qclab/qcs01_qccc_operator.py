"""S6.4: QC-CC joint linear operator with one shared switch target.

Reuse only the MIX cache builder and chronological link kernels.
Adaptive causal RHS is nonzero at the root, unlike homogeneous MIX.
All coordinates use unweighted real Frobenius pairings, twice-spin keys.
"""
from dataclasses import dataclass
import numpy as np
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_mix_operator import build_mix_operator, cache_capacity, herm
from .qcs01_mix_cone import terminal_blocks
from .qcs01_su2_fo4_causal import add
from . import qcs01_qccc_causal as causal

SCHEMA="QCL-S6-04-QCCC-JOINT-OPERATOR-1"


def pairing(a,b):
    ac,asw=a;bc,bsw=b
    if asw.shape!=bsw.shape:
        raise ValueError("Mismatched switch shapes")
    return causal.pairing(ac,bc)+float(np.vdot(asw,bsw).real)


@dataclass(frozen=True)
class QCCCOperator:
    pairs:tuple
    operators:dict
    target:np.ndarray
    kernel_bytes:int

    def forward(self,blocks):
        if set(blocks)!=set(ORDER_TYPES):
            raise ValueError("Expected all six terminal histories")
        x={o:terminal_blocks(blocks[o]) for o in ORDER_TYPES}
        tree=causal.causal_map(x)
        switch=np.zeros_like(self.target)
        for o in ORDER_TYPES:
            spin={j//2:v for j,v in x[o].items()}
            for i,op in enumerate(self.operators[o]):
                switch[i]+=herm(op.forward(spin))
        return tree,switch

    def rhs(self):
        return causal.rhs(),self.target

    def residual(self,blocks):
        tree,switch=self.forward(blocks)
        b,_=self.rhs()
        return {h:add(v,b[h],-1.) for h,v in tree.items()},switch-self.target

    def adjoint(self,duals):
        z,y=duals
        y=np.asarray(y,complex)
        if y.shape!=self.target.shape or not np.isfinite(y).all():
            raise ValueError("Invalid shared switch multiplier")
        if any(np.linalg.norm(v-v.conj().T)>1e-9 for v in y):
            raise ValueError("Expected Hermitian switch multipliers")
        result=causal.causal_adjoint(z)
        for o in ORDER_TYPES:
            for op,v in zip(self.operators[o],y):
                for j,g in op.adjoint(v).items():
                    result[o][2*j]+=herm(g)
        return result


def build_qccc_operator(root,*,pair_count=8,cache_limit_mib=384):
    cached=build_mix_operator(root,pair_count=pair_count,cache_limit_mib=cache_limit_mib)
    return QCCCOperator(cached.pairs,cached.operators,cached.target,cached.kernel_bytes)
