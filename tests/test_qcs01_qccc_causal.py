"""Shared-prefix flow and adjoint; independent physical-basis checks."""
import numpy as np
import pytest
from qclab.qcs01_qccc_tree import histories
from qclab.qcs01_qccc_causal import (
    rhs,causal_map,causal_adjoint,recover_prefixes,residual,residual_norms,
    pairing,physical_trace,
)
from qclab.qcs01_qccc_dense_reference import (
    residual as dense_residual,explicit_residual,recover as dense_recover,
)
from qclab.qcs01_su2_fo4_causal import zero,causal_map as fo_map
from qclab.qcs01_su2_reduced import lift_small
from qclab.qcs01_mix_cone import homogeneous_causal_map


def random_blocks(template,rng):
    out={}
    for j,v in template.items():
        a=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
        out[j]=(a+a.conj().T)/2
    return out


def random_leaves(a,b,rng):
    return {h:random_blocks(zero(2*(a+b)+2,2),rng) for h in histories(a,b)[-1]}


def depolarizing(a,b):
    n=a+b
    return {j:np.eye(v.shape[0],dtype=complex)/(4*2**n)
            for j,v in zero(2*n+2,2).items()}


def mixture(a,b):
    leaves=histories(a,b)[-1]
    weights=np.arange(1,len(leaves)+1,dtype=float)
    weights/=weights.sum()
    return {h:{j:p*v for j,v in depolarizing(a,b).items()} for h,p in zip(leaves,weights)}


@pytest.mark.parametrize("a,b",[(1,0),(1,1),(2,1),(1,2),(2,2)])
def test_shared_prefix_adjoint(a,b):
    rng=np.random.default_rng(620+a*10+b)
    w=random_leaves(a,b,rng)
    y={h:random_blocks(v,rng) for h,v in rhs(a,b).items()}
    lhs=pairing(causal_map(w,a,b),y)
    right=pairing(w,causal_adjoint(y,a,b))
    np.testing.assert_allclose(lhs,right,rtol=1e-11,atol=1e-8)


@pytest.mark.parametrize("a,b",[(1,0),(1,1),(2,1),(1,2),(2,2)])
def test_mixture_embedding_and_prefix_psd(a,b):
    w=mixture(a,b)
    assert physical_trace(w)==pytest.approx(4*2**(a+b))
    assert max(residual_norms(w,a,b).values())<1e-10
    r,s=recover_prefixes(w,a,b)
    assert len(r)==sum(map(len,histories(a,b)[1:]))
    assert min(np.linalg.eigvalsh(v).min() for q in (r,s) for x in q.values() for v in x.values())>=-1e-12


@pytest.mark.parametrize("a,b",[(1,0),(1,1)])
def test_dense_reduced_residual_norms_and_cross_pairing(a,b):
    rng=np.random.default_rng(621+a*10+b)
    n=a+b
    w=random_leaves(a,b,rng)
    v=random_leaves(a,b,rng)
    def lift(x):
        return {h:lift_small(n,{j//2:m for j,m in t.items()}) for h,t in x.items()}
    ew,ev=residual(w,a,b),residual(v,a,b)
    dw,dv=dense_residual(lift(w),a,b),dense_residual(lift(v),a,b)
    for h in ew:
        # Physical Hilbert--Schmidt pairing includes irrep dimensions.
        for x,y,X,Y in ((ew[h],ew[h],dw[h],dw[h]),(ew[h],ev[h],dw[h],dv[h])):
            red=sum((j+1)*np.vdot(m,y[j]).real for j,m in x.items())
            dense=np.vdot(X,Y).real
            np.testing.assert_allclose(red,dense,rtol=1e-11,atol=1e-9)


def test_single_leaf_matches_fo_map():
    rng=np.random.default_rng(622)
    w=random_leaves(2,2,rng)
    for h in w:
        if h!="ABAB":w[h]=zero(10,2)
    got=causal_map(w)
    expected=fo_map(w["ABAB"])
    for i,h in enumerate(("","A","AB","ABA","ABAB")):
        for j in expected[i]:
            np.testing.assert_allclose(got[h][j],expected[i][j],atol=1e-10)
    assert max(np.linalg.norm(v) for h,s in got.items() if h not in ("","A","AB","ABA","ABAB") for v in s.values())==0


@pytest.mark.parametrize("a,b",[(1,1),(2,1),(2,2)])
def test_input_control_selects_order_not_independent_fo_leaves(a,b):
    # Measure incoming control in Z, select order, discard all quantum
    # outputs and prepare depolarized F. Target/slot systems are invariant.
    leaves=histories(a,b)[-1]
    w={h:zero(2*(a+b)+2,2) for h in leaves}
    for c,h in enumerate((leaves[0],leaves[-1])):
        for j,v in depolarizing(a,b).items():
            d=v.shape[0]//2
            v[(1-c)*d:(2-c)*d,:]=0
            v[:,(1-c)*d:(2-c)*d]=0
            w[h][j]=v
    assert max(residual_norms(w,a,b).values())<1e-10
    assert physical_trace(w)==pytest.approx(4*2**(a+b))
    if a+b in (2,4):
        for h in (leaves[0],leaves[-1]):
            # A selected branch is not a scalar-normalized FO comb.
            assert max(np.linalg.norm(v) for s in homogeneous_causal_map(w[h],n_slots=a+b) for v in s.values())>.1


def test_dense_later_choice_depends_on_first_box_output():
    # A first; measure O1 in Z and choose the remaining order accordingly.
    # Explicit independent prefixes, not recovered by the algorithm.
    eye=np.eye(2,dtype=complex);P=np.eye(4,dtype=complex)
    q=[np.diag([1.,0.]),np.diag([0.,1.])]
    leaves=histories(2,1)[-1]
    w={h:np.zeros((1024,1024),complex) for h in leaves}
    r={h:np.zeros((2*4**k,)*2,complex)
       for k,level in enumerate(histories(2,1)[1:],1) for h in level}
    r["A"]=np.kron(P,eye/2)
    for h,e in zip(("AAB","ABA"),q):
        r[h[:2]]=np.kron(np.kron(r["A"],e),eye/2)
        r[h]=np.kron(np.kron(r[h[:2]],eye),eye/2)
        w[h]=np.kron(np.kron(r[h],eye),P/4)
    assert max(np.linalg.norm(v) for v in explicit_residual(w,r,2,1).values())<1e-12
    recovered=dense_recover(w,2,1)
    for h in r:np.testing.assert_allclose(recovered[h],r[h],atol=1e-12)
    assert sum(np.trace(v).real for v in w.values())==32
    # The two O1 projectors give unequal conditional order probabilities.
    assert not np.allclose(r["AA"],r["AB"])


def test_linearity():
    rng=np.random.default_rng(623)
    x=random_leaves(1,1,rng);y=random_leaves(1,1,rng)
    z={h:{j:2*v-3*y[h][j] for j,v in b.items()} for h,b in x.items()}
    ax,ay,az=(causal_map(v,1,1) for v in (x,y,z))
    for h in az:
        for j,v in az[h].items():np.testing.assert_allclose(v,2*ax[h][j]-3*ay[h][j],atol=1e-10)


def test_reject_missing_leaf_and_dual_history():
    w=mixture(1,1);w.pop("AB")
    with pytest.raises(ValueError):causal_map(w,1,1)
    y=rhs(1,1);y.pop("A")
    with pytest.raises(ValueError):causal_adjoint(y,1,1)


def test_dense_four_slot_guard():
    with pytest.raises(MemoryError):dense_residual({},2,2)
