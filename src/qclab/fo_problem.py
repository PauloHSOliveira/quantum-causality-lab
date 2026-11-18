"""First four-slot FO/ABAB true-switch *test fixtures*, not a solved SDP.

The explicit candidate is a fixed-order *memoryless* circuit whose pre-map
traces control and whose post-map prepares |0> control. This is a valid FO
strategy but only a restrictive subset of all quantum combs. The target is
always the genuine coherent quantum switch on control+target.
"""
from __future__ import annotations
from fractions import Fraction
import math
import numpy as np
from .channels import (Choi,PAULI,choi_from_kraus,unitary,
                       noisy_unitary,switch_choi,sequential_chois,is_cptp)
from .exact import binary_icosahedral_quaternions,quaternion_to_rotation,rotations_icosahedron
from .fo_comb import slot_labels


def q5_real(x):
    return float(x.a)+float(x.b)*math.sqrt(5)


def canonical_icosahedral_unitaries():
    """Select one lift q or -q deterministically for each exact rotation R."""
    roots={}
    for q in binary_icosahedral_quaternions():
        r=quaternion_to_rotation(q)
        key=tuple((float(t.a),float(t.b)) for t in q)
        if r not in roots or key<roots[r][0]:roots[r]=(key,q)
    ans=[]
    for r in rotations_icosahedron():
        if r not in roots: raise AssertionError('Missing binary lift')
        q=roots[r][1]
        w,x,y,z=[q5_real(t) for t in q]
        U=w*PAULI[0]-1j*(x*PAULI[1]+y*PAULI[2]+z*PAULI[3])
        if not np.allclose(U.conj().T@U,np.eye(2),atol=2e-13):
            raise AssertionError('SU(2) lift not unitary')
        ans.append(U)
    return tuple(ans)


def control_discard_pre() -> Choi:
    # CT input (C first, T second), output T; trace control.
    ops=[np.kron(np.array([[1,0]],dtype=complex),np.eye(2)),
         np.kron(np.array([[0,1]],dtype=complex),np.eye(2))]
    return choi_from_kraus(ops,'P','I1')


def control_zero_post() -> Choi:
    # Input target, output control+target; prepare |0> control.
    op=np.kron(np.array([[1],[0]],dtype=complex),np.eye(2))
    return choi_from_kraus([op],'O4','F')


def fo_abab_memoryless_strategy(A: Choi,B: Choi) -> Choi:
    """A1 then B1 then A2 then B2; keeps target but resets control."""
    pre=control_discard_pre()
    post=control_zero_post()
    slots=[A,B,A,B]
    # Id between slots: explicit, known, zero black-box queries.
    bridges=[unitary(np.eye(2)) for _ in range(3)]
    comb=[pre]
    for i,slot in enumerate(slots):
        comb.append(slot)
        if i<3:comb.append(bridges[i])
    comb.append(post)
    out=sequential_chois(comb)
    if not is_cptp(out) or out.d_in!=4 or out.d_out!=4:
        raise AssertionError('Invalid FO circuit')
    return out


def four_slot_switch_samples(indices_a,indices_b,eta=0.5,lam=0.5):
    """True switch targets and bona fide FO candidates for a small finite set."""
    unitaries=canonical_icosahedral_unitaries()
    if any(not 0<=i<60 for i in (*indices_a,*indices_b)):
        raise ValueError('Rotation index out of bounds')
    if not 0<=eta<=1 or not 0<=lam<=1:raise ValueError('Noise must be within [0,1]')
    results=[]
    for a in indices_a:
        A=noisy_unitary(unitaries[a],eta)
        for b in indices_b:
            B=noisy_unitary(unitaries[b],lam)
            target=switch_choi(A,B)
            candidate=fo_abab_memoryless_strategy(A,B)
            if not (is_cptp(target) and is_cptp(candidate)):
                raise AssertionError('Not CPTP')
            results.append({'A_icosahedral_index':a,'B_icosahedral_index':b,
                'target_chosen':'COHERENT_QUANTUM_SWITCH',
                'candidate_chosen':'FO_ABAB_MEMORYLESS_CONTROL_RESET',
                'dimension':list(target.data.shape),
                'target_trace_real':float(np.trace(target.data).real),
                'candidate_trace_real':float(np.trace(candidate.data).real),
                'frobenius_gap_diagnostic':float(np.linalg.norm(target.data-candidate.data)),
                'half_diamond_error':None,
                'error_certified':False,
                'comparison_not_an_sdp':True})
    return results
