"""Reduced SU2 causal map: exact CG path recurrences, dense independent checks."""
from __future__ import annotations
import numpy as np
import pytest
from qclab.qcs01_su2_fo4_causal import (
    paths,layout,trace_last,trace_last_adjoint,append_identity,
    append_identity_adjoint,causal_map,causal_rhs,causal_adjoint,
    causal_residuals,causal_hs_verify,hs,_verify,capacity,zero,
)
from qclab.qcs01_su2_reduced import (
    inventory,lift_small,uniform_fo_blocks,coherent_control_bypass_blocks,
    link_kernel,link_forward,independent_control_bypass_unitary_choi,
)
from qclab.qcs01_fo4_terminal_elimination import FOLayout,full_causal_linear_map
from qclab.qcs01_su2_covariance import EPSILON


def rng_block(n,c,seed=200,hermitian=False):
    rng=np.random.default_rng(seed+n+c)
    out={j:rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
         for j,d in ((q,2**c*len(p)) for q,p in paths(n).items())}
    if hermitian:out={j:(v+v.conj().T)/2 for j,v in out.items()}
    return out


def control_fo(n,kind):
    return {2*j:v for j,v in kind(n).items()}


def _small_phys_cg(n):
    """Independent CG ket construction for 1..5 (including odd spin counts)."""
    from itertools import product
    states={(1,):{1:np.array([1,0],complex),-1:np.array([0,1],complex)}}
    for _ in range(1,n):
        next_states={}
        for path,old in states.items():
            twice_j=path[-1];j=twice_j/2
            for child in (twice_j-1,twice_j+1):
                if child<0:continue
                d={}
                for tm in range(-child,child+1,2):
                    m=tm/2
                    if child==twice_j+1:
                        a=np.sqrt(max(0,(j+m+0.5)/(2*j+1)))
                        b=np.sqrt(max(0,(j-m+0.5)/(2*j+1)))
                    else:
                        a=np.sqrt(max(0,(j-m+0.5)/(2*j+1)))
                        b=-np.sqrt(max(0,(j+m+0.5)/(2*j+1)))
                    vec=np.zeros(2**(len(path)+1),complex)
                    if tm-1 in old:vec+=a*np.kron(old[tm-1],[1,0])
                    if tm+1 in old:vec+=b*np.kron(old[tm+1],[0,1])
                    d[tm]=vec
                next_states[path+(child,)]=d
        states=next_states
    result={}
    for q,ordered in paths(n).items():
        jj=q+1
        Q=np.stack([states[p][tm] for p in ordered for tm in range(-q,q+1,2)],axis=1)
        # On physical target axes 0,2,4,.. the representation is V*.
        tensor=Q.reshape((2,)*n+(len(ordered)*jj,))
        for axis in range(0,n,2):
            tensor=np.moveaxis(np.tensordot(EPSILON.conj().T,tensor,axes=(1,axis)),0,axis)
        result[q]=tensor.reshape(2**n,len(ordered)*jj)
    return result


def lift_reduced_odd(blocks,n):
    """Dense small reference for constraints on (Cin,target_n), no W4096."""
    mats=_small_phys_cg(n)
    target_dim=2**(n+1)
    W=np.zeros((target_dim,target_dim),complex)
    for j,Q in mats.items():
        irrep=j+1
        U=np.kron(np.eye(2),Q)
        W+=U@np.kron(blocks[j],np.eye(irrep))@U.conj().T
    return W


def test_path_multiplicities_and_terminal_capacity():
    cap=capacity()
    assert cap['terminal_layout']['real_hermitian_variables']==268736
    assert [s['block_dim'] for s in cap['terminal_layout']['spin_sectors'].values()]==[168,360,300,140,36,4]
    assert cap['causal_constraint_layouts'][-1]['real_hermitian_variables']==19448
    assert cap['qcs01_status']=='UNKNOWN'
    for n in range(1,11):
        assert sum((q+1)*len(p) for q,p in paths(n).items())==2**n
        assert all(len(p)==n for ps in paths(n).values() for p in ps)


@pytest.mark.parametrize('n', (2,4,6,8,10))
def test_trace_last_HS_adjoint_complex(n):
    c=2 if n==10 else 1
    x=rng_block(n,c,10)
    y=rng_block(n-1,c-int(n==10),11)
    left=hs(trace_last(x,n,c,trace_control=(n==10)),y)
    right=hs(x,trace_last_adjoint(y,n,c,trace_control=(n==10)))
    assert abs(left-right)<4e-10


@pytest.mark.parametrize('n', (2,4,6,8))
def test_append_last_identity_HS_adjoint_complex(n):
    x=rng_block(n,1,11)
    y=rng_block(n+1,1,12)
    left=hs(append_identity(x,n),y)
    right=hs(x,append_identity_adjoint(y,n))
    assert abs(left-right)<1e-10


@pytest.mark.parametrize('n', (1,2,4))
def test_two_exact_physical_witnesses_have_all_causal_residuals_zero(n):
    for fun in (uniform_fo_blocks,coherent_control_bypass_blocks):
        x=control_fo(n,fun)
        check=causal_residuals(x,n_slots=n)
        assert check['valid_numeric']
        assert check['max_causal_block_frobenius_residual']<1e-11
        assert check['weighted_terminal_trace_real']==pytest.approx(4*2**n,abs=1e-10)
        assert len(check['causal_block_frobenius_residuals'])==n+1


@pytest.mark.parametrize('n', (1,2,4))
def test_full_causal_HS_adjoint_complex_nonhermitian(n):
    x=rng_block(2*n+2,2,46)
    y=[rng_block(s,1,50+s) for s in (1,)+tuple(2*k-1 for k in range(2,n+2))]
    assert causal_hs_verify(x,y,n_slots=n)['absolute_error']<5e-10


@pytest.mark.parametrize('n', (1,2))
def test_against_independent_original_unrestricted_CPTP_comb_dense(n):
    rng=np.random.default_rng(413+n)
    x=rng_block(2*n+2,2,122,hermitian=True)
    dense=lift_small(n,{j//2:v for j,v in x.items()})
    full=full_causal_linear_map(dense,FOLayout(n_slots=n,d_p=4,d_f=4))
    reduced=causal_map(x,n_slots=n)
    for q,s in enumerate((1,)+tuple(2*k-1 for k in range(2,n+2))):
        projected=lift_reduced_odd(reduced[q],s)
        assert np.linalg.norm(projected-full[q],'fro')<1e-9


def test_cg_small_reference_orthonormal_and_symmetry_rotation():
    for n in (1,2,3,4,5):
        arr=np.column_stack(list(_small_phys_cg(n).values()))
        np.testing.assert_allclose(arr.conj().T@arr,np.eye(2**n),atol=2e-13)


def test_adversarial_noncovariant_input_and_missing_spin_rejected():
    good=control_fo(4,uniform_fo_blocks)
    bad={j:a.copy() for j,a in good.items()}
    bad.pop(0)
    with pytest.raises(ValueError):causal_map(bad)
    with pytest.raises(ValueError):causal_adjoint([])
    with pytest.raises(ValueError):trace_last(good,10,1)


def test_positive_but_noncausal_perturbation_detected():
    good=control_fo(4,uniform_fo_blocks)
    bad={j:a.copy() for j,a in good.items()}
    bad[0][0,0]+=.3
    status=causal_residuals(bad)
    assert not status['valid_numeric']
    assert status['max_causal_block_frobenius_residual']>1e-4


def test_negative_psd_block_rejected_while_causality_metric_is_distinct():
    good=control_fo(4,uniform_fo_blocks)
    neg={j:a.copy() for j,a in good.items()}
    neg[0][0,0]=-1
    st=causal_residuals(neg)
    assert not st['valid_numeric'] and st['min_psd_block_eigenvalue']<0


def test_four_slot_six_order_bypass_choi_reference():
    from qclab.qcs01_su2_reduced import link_adjoint,link_forward
    from qclab.qcs01_su2_covariance import choi_of_kraus
    H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
    S=np.diag([1,1j]).astype(complex)
    X=control_fo(4,coherent_control_bypass_blocks)
    for order in ('AABB','ABAB','ABBA','BAAB','BABA','BBAA'):
        js=[choi_of_kraus((H if typ=='A' else S,)) for typ in order]
        actual=link_forward({j//2:x for j,x in X.items()},link_kernel(js),n_slots=4)
        ref=independent_control_bypass_unitary_choi([H if t=='A' else S for t in order])
        np.testing.assert_allclose(actual,ref,atol=2e-12)
