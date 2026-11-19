"""Structured four-slot CT causal-circuit link and Hermitian-HS adjoint.

Implements a *restricted, explicitly parameterized CPTP circuit family* with a
qubit memory bypassing the four unknown qubit boxes. It does NOT parameterize
all four-slot fixed-order combs and cannot certify FO/QCS-01 feasibility.

Input/output P/F are (control,target) qubit pairs (dim=4). Each physical slot
Ik,Ok is a qubit (dim=2); a memory qubit Mk bypasses each black box. The process
maps are pre P -> (I1,M1), bridge (Ok,Mk)->(I{k+1},M{k+1}), and post
(O4,M4)->F, in exactly that local tensor order. The Choi convention is
unnormalized input⊗output, and link contractions pair *same* Choi indices
(equivalently HS contraction with the transpose of the slot Choi).

We never allocate the unrestricted 4096x4096 Hermitian process variable.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import permutations
import re
import numpy as np

SCHEMA='QCL-S4-FO4-STRUCTURED-LINK-1'
SCOPE='FO4_CT_MEMORY_QUBIT_CIRCUIT_SUBFAMILY_AND_FULL_LINK_ADJOINT_KERNEL; NOT_GENERAL_FO_SDP; NOT_QCS01'
CONVENTIONS_ID='QCL-MATH-001/v0.2.1'
ORDERS=tuple(''.join(p) for p in sorted(set(permutations('AABB'))))
ALL_FACTORS=(4,2,2,2,2,2,2,2,2,4)
TERMINAL_HILBERT_DIM=4096
DEFAULT_MAX_INTERMEDIATE_ELEMENTS=1 << 16


def _as_mat(name, x, shape):
    a=np.asarray(x, dtype=np.complex128)
    if a.shape!=shape or not np.isfinite(a).all():
        raise ValueError(f'{name}: expected finite {shape} complex matrix')
    return a


def _partial_trace_output(j,di,do):
    return np.einsum('iojo->ij',j.reshape(di,do,di,do),optimize=True)


def _choi_unitary(u):
    u=_as_mat('unitary',u,(4,4))
    if not np.allclose(u.conj().T@u,np.eye(4),atol=1e-12,rtol=0):
        raise ValueError('Expected a unitary quantum circuit map')
    v=u.T.reshape(-1)
    return np.outer(v,v.conj())


@dataclass(frozen=True)
class FourSlotMemoryCircuit:
    """Five small CPTP maps. Inner memory M1..M4 has dimension two."""
    pre:np.ndarray
    bridges:tuple[np.ndarray,np.ndarray,np.ndarray]
    post:np.ndarray

    def __post_init__(self):
        pre=_as_mat('pre',self.pre,(16,16))
        bridges=tuple(self.bridges)
        if len(bridges)!=3:raise ValueError('Require exactly three memory bridges')
        bridges=tuple(_as_mat('bridge',x,(16,16)) for x in bridges)
        post=_as_mat('post',self.post,(16,16))
        for name,a,di,do in [('pre',pre,4,4),
                             *[(f'bridge{k}',a,4,4) for k,a in enumerate(bridges,1)],
                             ('post',post,4,4)]:
            if np.linalg.norm(a-a.conj().T,'fro')>1e-10:
                raise ValueError(f'{name} is not Hermitian')
            if np.linalg.eigvalsh((a+a.conj().T)/2).min() < -1e-10:
                raise ValueError(f'{name} is not PSD')
            if np.linalg.norm(_partial_trace_output(a,di,do)-np.eye(di),'fro')>1e-10:
                raise ValueError(f'{name} not trace preserving')
        object.__setattr__(self,'pre',pre.copy())
        object.__setattr__(self,'bridges',tuple(b.copy() for b in bridges))
        object.__setattr__(self,'post',post.copy())


def control_bypass_circuit() -> FourSlotMemoryCircuit:
    """CT control travels as memory; target passes the four boxes in sequence.

    pre: SWAP maps CT=(C,T) -> (I1=T,M1=C).
    bridges: identity (Ok,Mk) -> (I{k+1},M{k+1}).
    post: SWAP maps (O4=T,M4=C) -> (C.out,T.out).
    """
    swap=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]],complex)
    return FourSlotMemoryCircuit(_choi_unitary(swap),
                                 (_choi_unitary(np.eye(4)),)*3,
                                 _choi_unitary(swap))


def slot_chois_for_order(order:str,choi_a,choi_b):
    if order not in ORDERS:raise ValueError('Not a valid two-A/two-B four-slot order')
    a=_as_mat('J_A',choi_a,(4,4));b=_as_mat('J_B',choi_b,(4,4))
    return tuple(a if t=='A' else b for t in order)


def _network_args(circuit:FourSlotMemoryCircuit, slots, *,adjoint_y=None):
    """Explicit row/col tensor labels; no 4096x4096 intermediate.

    P row=0 col=1, F row=2 col=3. Slot k has Ik=(4+4k,5+4k),
    Ok=(6+4k,7+4k), memory Mk=(20+2k,21+2k).
    """
    if not isinstance(circuit,FourSlotMemoryCircuit):raise TypeError('CPTP memory circuit required')
    if len(slots)!=4:raise ValueError('Four independent slot Chois required')
    a=[circuit.pre.reshape(4,2,2,4,2,2),[0,4,20,1,5,21]]
    for k in range(4):
        slot=_as_mat('slot'+str(k+1),slots[k],(4,4))
        a.extend((slot.reshape(2,2,2,2),[4+4*k,6+4*k,5+4*k,7+4*k]))
        if k!=3:
            a.extend((circuit.bridges[k].reshape((2,)*8),
                      [6+4*k,20+2*k,8+4*k,22+2*k,
                       7+4*k,21+2*k,9+4*k,23+2*k]))
    a.extend((circuit.post.reshape(2,2,4,2,2,4),[18,26,2,19,27,3]))
    if adjoint_y is not None:
        y=_as_mat('Y on P-F Choi',adjoint_y,(16,16))
        # <W,L*(Y)> uses conjugated W process maps and conjugated slot
        # Choi entries, and unconjugated Y. Do not conjugate Y.
        a=[z.conj() if isinstance(z,np.ndarray) else z for z in a]
        a.extend((y.reshape(4,4,4,4),[0,2,1,3]))
        return a,[]
    return a,[0,2,1,3]


def _einsum_with_gate(arguments,output,*,max_intermediate_elements=DEFAULT_MAX_INTERMEDIATE_ELEMENTS):
    if type(max_intermediate_elements) is not int or max_intermediate_elements<1:
        raise ValueError('Intermediate element limit must be positive integer')
    path,info=np.einsum_path(*arguments,output,optimize='greedy')
    match=re.search(r"Largest intermediate:\s*([0-9.eE+-]+)\s+elements", str(info))
    if not match:
        raise RuntimeError("Cannot audit numpy.einsum_path intermediate memory estimate")
    peak=int(float(match.group(1)))
    if peak>max_intermediate_elements:
        raise MemoryError(f'Contraction planned intermediate {peak} complex elements > limit {max_intermediate_elements}')
    result=np.einsum(*arguments,output,optimize=path)
    return result,{'largest_intermediate_elements':peak,
                   'largest_intermediate_complex128_bytes':peak*16,
                   'full_terminal_dense_complex128_bytes':TERMINAL_HILBERT_DIM**2*16,
                   'full_terminal_matrix_materialized':False,
                   'path_method':'numpy_einsum_path_greedy'}


def forward(circuit:FourSlotMemoryCircuit,slots,*,max_intermediate_elements=DEFAULT_MAX_INTERMEDIATE_ELEMENTS):
    """Structured L(W)[J1,J2,J3,J4] on the CT interface (16x16 Choi)."""
    args,out=_network_args(circuit,slots)
    result,metrics=_einsum_with_gate(args,out,max_intermediate_elements=max_intermediate_elements)
    return np.asarray(result).reshape(16,16),metrics


def forward_repeated(circuit,order,choi_a,choi_b,**kwargs):
    """Bind A1=A2 and B1=B2 only at channel insertion."""
    return forward(circuit,slot_chois_for_order(order,choi_a,choi_b),**kwargs)


def forward_linear_combination(terms,slots,*,max_intermediate_elements=DEFAULT_MAX_INTERMEDIATE_ELEMENTS):
    """Apply the linear map to a small sum of factorized W process operators.

    Arbitrary complex coefficients allowed for algebraic tests; with such
    coefficients the resulting W need not be a physical deterministic comb.
    """
    terms=tuple(terms)
    if not terms:raise ValueError('At least one factored circuit term required')
    out=np.zeros((16,16),complex)
    metrics=[]
    for c,circuit in terms:
        coeff=complex(c)
        if not np.isfinite(coeff):raise ValueError('Nonfinite coefficient')
        value,meta=forward(circuit,slots,max_intermediate_elements=max_intermediate_elements)
        out+=coeff*value
        metrics.append(meta)
    return out,metrics


@dataclass(frozen=True)
class FourSlotAdjointKernel:
    """Lazy Hilbert-Schmidt adjoint L*Y over the FULL four-slot W space.

    This object represents all entries of the linear adjoint, but never
    materializes the 4096x4096 matrix. Evaluating it on a factorized W is
    a contraction, NOT a general SDP cone or a solver-ready representation.
    """
    slots:tuple[np.ndarray,np.ndarray,np.ndarray,np.ndarray]
    y:np.ndarray

    def __post_init__(self):
        if len(self.slots)!=4:raise ValueError('Expected four slot matrices')
        object.__setattr__(self,'slots',tuple(_as_mat('slot',s,(4,4)).copy() for s in self.slots))
        object.__setattr__(self,'y',_as_mat('Y',self.y,(16,16)).copy())

    def entry(self,row:int,column:int)->complex:
        if not all(type(i) is int and 0<=i<TERMINAL_HILBERT_DIM for i in (row,column)):
            raise IndexError('Full 4096-dimensional process row/column required')
        r=np.unravel_index(row,ALL_FACTORS)
        c=np.unravel_index(column,ALL_FACTORS)
        value=self.y[r[0]*4+r[-1],c[0]*4+c[-1]]
        for k,j in enumerate(self.slots):
            i=1+2*k;o=i+1
            value*=np.conj(j[2*r[i]+r[o],2*c[i]+c[o]])
        return complex(value)

    def dense(self,*,max_hilbert_dim=256):
        """Always refuse dangerous full-size materialization of four slots."""
        if TERMINAL_HILBERT_DIM>max_hilbert_dim:
            raise MemoryError('Dense adjoint 4096x4096 forbidden; use entry/overlap')
        raise RuntimeError('No dense four-slot adjoint implementation')

    def overlap_with_circuit(self,circuit,*,max_intermediate_elements=DEFAULT_MAX_INTERMEDIATE_ELEMENTS):
        """Independent network contraction for <W,L*(Y)> (complex scalar)."""
        args,out=_network_args(circuit,self.slots,adjoint_y=self.y)
        scalar,metrics=_einsum_with_gate(args,out,max_intermediate_elements=max_intermediate_elements)
        return complex(scalar),metrics


def adjoint_linear_combination_overlap(kernel,terms,*,max_intermediate_elements=DEFAULT_MAX_INTERMEDIATE_ELEMENTS):
    """<sum c_i W_i, L*(Y)> = sum conj(c_i) <W_i,L*(Y)>."""
    if not isinstance(kernel,FourSlotAdjointKernel):raise TypeError('Adjoint kernel required')
    terms=tuple(terms)
    if not terms:raise ValueError('At least one term required')
    value=0j
    for c,circuit in terms:
        coeff=complex(c)
        if not np.isfinite(coeff):raise ValueError('Nonfinite coefficient')
        overlap,_=kernel.overlap_with_circuit(circuit,max_intermediate_elements=max_intermediate_elements)
        value+=coeff.conjugate()*overlap
    return value


def adjoint(slots,y)->FourSlotAdjointKernel:
    return FourSlotAdjointKernel(tuple(slots),y)


def channeled_choi_unitary(u):
    """Physical slot Choi for arbitrary finite 2x2 unitary. Test helper."""
    a=np.asarray(u,dtype=complex)
    if a.shape!=(2,2) or not np.allclose(a.conj().T@a,np.eye(2),atol=1e-12):
        raise ValueError('Expected 2x2 unitary')
    v=a.T.reshape(-1)
    return np.outer(v,v.conj())


def independent_control_target_serial_unitary(slot_unitaries):
    """Independent 4x4 CT-unitary circuit reference with control bypass."""
    if len(slot_unitaries)!=4:raise ValueError('Require four boxes')
    u=np.eye(2,dtype=complex)
    for j in slot_unitaries:
        a=np.asarray(j,dtype=complex)
        if a.shape!=(2,2) or not np.allclose(a.conj().T@a,np.eye(2),atol=1e-12):
            raise ValueError('Expected unitary boxes')
        u=a@u
    ct=np.kron(np.eye(2),u)
    v=ct.T.reshape(-1)
    return np.outer(v,v.conj())
