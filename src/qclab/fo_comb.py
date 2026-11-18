"""Fixed-order quantum-comb pilot: explicit causal trace constraints.

All slots are independent, uniquely labeled. The top-level positive process
operator contains P, I_k/O_k in visit order, F. This does NOT implement the
complete unknown-channel minimax SDP or the QC-CC cone.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import permutations
import math
import numpy as np
from .channels import Choi, is_cptp, link_product, trace_output
from .tensors import LabeledOperator, partial_trace

SLOT_TYPES=('A','A','B','B')


def fo_type_orders() -> tuple[tuple[str,...], ...]:
    """All six distinct type orders under two repeated A and B boxes."""
    return tuple(sorted(set(permutations(SLOT_TYPES))))


def slot_labels(order: tuple[str,...]) -> tuple[str,...]:
    counters={'A':0,'B':0}
    result=[]
    for typ in order:
        if typ not in counters: raise ValueError('Expected A/B slot types')
        counters[typ]+=1
        if counters[typ]>2: raise ValueError('Exceeded two-query budget')
        result.append(typ+str(counters[typ]))
    if len(order)!=4 or counters != {'A':2,'B':2}:
        raise ValueError('Four physical slots, two per black-box, required')
    return tuple(result)


def causal_hilbert_factors(n_slots:int, *,d_p:int=4,d_slot:int=2,d_f:int=4):
    if n_slots<1 or n_slots>4 or any(x<1 for x in (d_p,d_slot,d_f)):
        raise ValueError('Invalid comb dimension/slot count')
    factors=[('P',d_p)]
    for k in range(1,n_slots+1):
        factors.extend([(f'I{k}',d_slot),(f'O{k}',d_slot)])
    factors.append(('F',d_f))
    return tuple(factors)


def comb_prefix_dimensions(n_slots:int, *,d_p:int=4,d_slot:int=2,d_f:int=4):
    """W_1..W_n contain P I_1 O_1 ... O_{k-1} I_k; W_F is terminal."""
    dims=[d_p * d_slot**(2*k-1) for k in range(1,n_slots+1)]
    return tuple(dims+[d_p * (d_slot**(2*n_slots)) * d_f])


def causal_equality_counts(n_slots:int,*,d_p:int=4,d_slot:int=2,d_f:int=4):
    """Scalar real Hermitian equality ENTRIES, not independent row ranks.

    Tr_{I1}W1=I_P; Tr_{Ik}Wk=I_{O(k-1)} ⊗ W(k-1);
    Tr_F W_F= W_n ⊗ I_{On}. Prefix labels in chronological order.
    """
    counts=[d_p*d_p]
    for k in range(2,n_slots+1):
        dim_without_Ik=d_p*d_slot**(2*k-2)
        counts.append(dim_without_Ik**2)
    dim_without_F=d_p*d_slot**(2*n_slots)
    counts.append(dim_without_F**2)
    return tuple(counts)


def memoryless_comb(pre: Choi, bridges: tuple[Choi,...], post: Choi) -> LabeledOperator:
    """Valid full W for an explicit memoryless causal comb, small n only.

    Canonical labels P,I1,O1,I2,...,On,F. Does not allocate 4-slot matrix;
    use capacity gate before requesting a large dense witness.
    """
    n=len(bridges)+1
    if not 1<=n<=4: raise ValueError('1..4 slots are supported')
    # Explicitly prevent allocation of a giant dense 4-slot CT comb.
    prospective=pre.d_in * pre.d_out**(2*n) * post.d_out
    if prospective>256:
        raise MemoryError('Dense comb witness exceeds pilot limit (Hilbert dimension 256)')
    ops=(pre,)+bridges+(post,)
    if not all(is_cptp(op) for op in ops): raise ValueError('Expected CPTP processing')
    d=pre.d_out
    if (any(op.d_in!=d or op.d_out!=d for op in bridges) or post.d_in!=d):
        raise ValueError('All slot input/output dimensions must match')
    pieces=[pre.data,*(x.data for x in bridges),post.data]
    full=pieces[0]
    for piece in pieces[1:]: full=np.kron(full,piece)
    factors=causal_hilbert_factors(n,d_p=pre.d_in,d_slot=d,d_f=post.d_out)
    return LabeledOperator(full,tuple(s for s,_ in factors),tuple(v for _,v in factors))


def apply_comb_to_slots(w:LabeledOperator, slots:tuple[Choi,...]) -> Choi:
    """Contract every independent open slot to obtain external Choi(P->F)."""
    n=len(slots)
    factors=causal_hilbert_factors(n,d_p=w.dimensions[0],d_slot=slots[0].d_in,d_f=w.dimensions[-1])
    if w.labels!=tuple(s for s,_ in factors) or w.dimensions!=tuple(d for _,d in factors):
        raise ValueError('Labeled process operator differs from slot convention')
    if any(c.d_in!=w.dimensions[1] or c.d_out!=w.dimensions[1] for c in slots):
        raise ValueError('Slots must match Hilbert factor dimensions')
    m=len(factors)
    values=[w.data.reshape(w.dimensions+w.dimensions),list(range(2*m))]
    for k,slot in enumerate(slots):
        values.extend([slot.data.reshape(slot.d_in,slot.d_out,slot.d_in,slot.d_out),
                       [2*k+1,2*k+2,m+2*k+1,m+2*k+2]])
    result=np.einsum(*values,[0,m-1,m,2*m-1],optimize=True)
    return Choi(result.reshape(w.dimensions[0]*w.dimensions[-1],-1),'P','F',w.dimensions[0],w.dimensions[-1])


def verify_memoryless_causal_chain(pre:Choi, bridges:tuple[Choi,...],post:Choi,tol=1e-10) -> dict:
    """Validate all FO deterministic trace equalities for the explicit witness."""
    w=memoryless_comb(pre,bridges,post)
    n=len(bridges)+1
    levels=[]; data=pre.data
    for k in range(1,n+1):
        if k>1: data=np.kron(data,bridges[k-2].data)
        labels=('P',)+tuple(x for j in range(1,k+1) for x in ((f'I{j}',) if j==1 else (f'O{j-1}',f'I{j}')))
        levels.append(LabeledOperator(data,labels,tuple([pre.d_in]+[pre.d_out]*(2*k-1))))
    errs=[]
    first=partial_trace(levels[0],('I1',))
    errs.append(float(np.max(np.abs(first.data-np.eye(pre.d_in)))))
    for k in range(2,n+1):
        reduced=partial_trace(levels[k-1],(f'I{k}',))
        expected=np.kron(levels[k-2].data,np.eye(pre.d_out))
        errs.append(float(np.max(np.abs(reduced.data-expected))))
    reduced=partial_trace(w,('F',))
    expected=np.kron(levels[-1].data,np.eye(pre.d_out))
    errs.append(float(np.max(np.abs(reduced.data-expected))))
    for op in [*levels,w]:
        if np.min(np.linalg.eigvalsh(op.data)) < -tol: raise AssertionError('Witness not PSD')
    if max(errs)>tol: raise AssertionError('Comb causal trace equation failed')
    return {'valid':True,'n_slots':n,'errors':errs,'witness_dim':w.data.shape[0]}
