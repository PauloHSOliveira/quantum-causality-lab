"""Matrix-free per-pair linear equality oracle for SU(2)-reduced FO4.

The four slot link is linear in the independent FO comb sector blocks.
The affine target is the Kraus quantum-switch Choi (16x16). This creates
an oracle for exact *pointwise* equality, not a full 1225-pair conic solver.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .qcs01_su2_reduced import link_adjoint,link_forward,link_kernel,reduced_pairing
from .qcs01_switch_fo4 import ordered_slots,physical_pair,target_switch
from .qcs01_fo4_preflight import ORDER_TYPES

SCHEMA='QCL-S4-18-SWITCH-AFFINE-ORACLE-1'

@dataclass(frozen=True)
class PairOperator:
    order: str
    eta: float
    lam: float
    kernels: dict
    target: np.ndarray

    def forward(self,blocks):
        return link_forward(blocks,self.kernels,n_slots=4)

    def residual(self,blocks):
        return self.forward(blocks)-self.target

    def adjoint(self,external_dual):
        return link_adjoint(external_dual,self.kernels,n_slots=4)

    def residual_metrics(self,blocks):
        r=self.residual(blocks)
        return {'order':self.order,
                'frobenius_residual':float(np.linalg.norm(r,'fro')),
                'max_entry_residual':float(np.max(np.abs(r))),
                'qcs01_status':'UNKNOWN'}

    def pairing_error(self,blocks,external_dual):
        y=np.asarray(external_dual,complex)
        if y.shape!=(16,16) or not np.isfinite(y).all():
            raise ValueError('Expected finite 16x16 complex dual matrix')
        return abs(np.vdot(y,self.forward(blocks))-reduced_pairing(self.adjoint(y),blocks))


def make_pair_operator(order,a,b,eta,lam):
    if order not in ORDER_TYPES: raise ValueError('Unknown FO order')
    ja,jb=physical_pair(a,b,eta,lam)
    kernels=link_kernel(ordered_slots(order,ja,jb),n_slots=4)
    target=target_switch(a,b,eta,lam)
    if target.shape!=(16,16):raise AssertionError('Wrong external CT target dimension')
    target.setflags(write=False)
    return PairOperator(order,float(eta),float(lam),kernels,target)


def equality_inventory(n_pairs=35*35):
    if type(n_pairs) is not int or not 1<=n_pairs<=1225:
        raise ValueError('Requires 1..1225 pairs')
    # 256 complex entries = 512 real raw equalities, Hermitian dependencies.
    return {'schema_version':SCHEMA,'pairs':n_pairs,
            'raw_complex_scalar_equalities':256*n_pairs,
            'raw_real_scalar_equalities_upper_bound':512*n_pairs,
            'full_pair_matrix_materialized':False,
            'causal_constraints_automatically_enforced':False,
            'fo_solver_integrated':False,
            'qcs01_status':'UNKNOWN'}
