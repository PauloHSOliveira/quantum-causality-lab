"""S6.4 full joint operator regression at three frozen representative pairs."""
from pathlib import Path
import numpy as np
import pytest
from qclab.qcs01_qccc_operator import build_qccc_operator, cache_capacity, pairing
from qclab.qcs01_qccc_causal import pairing as tree_pairing, causal_map
from qclab.qcs01_mix_cone import uniform_bypass, homogeneous_causal_map
from qclab.qcs01_su2_fo4_causal import zero
from qclab.qcs01_fo4_preflight import ORDER_TYPES

ROOT=Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def op():
    return build_qccc_operator(ROOT,pair_count=3,cache_limit_mib=128)


def random_herm(v,rng):
    x=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
    return (x+x.conj().T)/2


def empty_leaves():
    return {o:zero(10,2) for o in ORDER_TYPES}


def zero_tree(op):
    return {h:{j:np.zeros_like(v) for j,v in s.items()} for h,s in op.rhs()[0].items()}


def test_capacity_and_payload(op):
    assert cache_capacity(8,384)["kernel_payload_bytes"]==206389248
    assert op.kernel_bytes==cache_capacity(3,128)["kernel_payload_bytes"]
    assert not op.target.flags.writeable
    assert len(op.pairs)==3 and any(i!=j for i,j in op.pairs)
    with pytest.raises(MemoryError):
        build_qccc_operator(ROOT,pair_count=8,cache_limit_mib=1)


def test_zero_forward_affine_residual_and_root_rhs(op):
    x=empty_leaves()
    c,s=op.forward(x)
    b,t=op.rhs()
    assert len(c)==19
    assert all(not np.any(v) for f in c.values() for v in f.values())
    assert not np.any(s)
    np.testing.assert_array_equal(b[""][1],np.eye(2))
    assert all(not np.any(v) for h,f in b.items() if h for v in f.values())
    z,y=op.residual(x)
    for h in b:
        for j in b[h]:np.testing.assert_array_equal(z[h][j],-b[h][j])
    np.testing.assert_array_equal(y,-t)
    assert pairing((b,t),(b,t))==pytest.approx(2+np.vdot(t,t).real)


@pytest.mark.parametrize("order",ORDER_TYPES)
def test_single_leaf_link_and_valid_flow(op,order):
    x=empty_leaves()
    x[order]={j:6*v for j,v in uniform_bypass()[order].items()}
    c,s=op.residual(x)
    ref=np.stack([p.forward({j//2:v for j,v in x[order].items()})
                  for p in op.operators[order]])
    np.testing.assert_allclose(s,ref-op.target,atol=1e-12)
    assert max(np.linalg.norm(v) for f in c.values() for v in f.values())<1e-10


def test_mixture_embedding(op):
    x=uniform_bypass()
    c,s=op.residual(x)
    ref=sum(np.stack([p.forward({j//2:v for j,v in x[o].items()})
                      for p in op.operators[o]]) for o in ORDER_TYPES)
    np.testing.assert_allclose(s,ref-op.target,atol=1e-12)
    assert max(np.linalg.norm(v) for f in c.values() for v in f.values())<1e-10


def test_adaptive_input_control_fixture(op):
    x=empty_leaves()
    for c,o in enumerate(("AABB","BBAA")):
        for j,v in x[o].items():
            d=len(v)//2
            v[c*d:(c+1)*d,c*d:(c+1)*d]=np.eye(d)/64
    z,s=op.residual(x)
    assert max(np.linalg.norm(v) for f in z.values() for v in f.values())<1e-10
    # Each branch has a nontrivial control-dependent selection,
    # hence cannot itself be a scalar-normalized FO comb.
    for o in ("AABB","BBAA"):
        assert max(np.linalg.norm(v) for f in homogeneous_causal_map(x[o]) for v in f.values())>.1
    # Both branches discard inputs and outputs, prepare I_F/4.
    # Sum is the complete depolarizing external channel for every pair.
    np.testing.assert_allclose(s+op.target,np.broadcast_to(np.eye(16)/4,s.shape),atol=1e-10)


def test_joint_adjoint_arbitrary_hermitian(op):
    rng=np.random.default_rng(604)
    x={o:{j:random_herm(v,rng)/100 for j,v in s.items()} for o,s in empty_leaves().items()}
    z={h:{j:random_herm(v,rng) for j,v in s.items()} for h,s in op.rhs()[0].items()}
    y=np.stack([random_herm(v,rng) for v in op.target])
    h=op.adjoint((z,y))
    np.testing.assert_allclose(pairing(op.forward(x),(z,y)),tree_pairing(x,h),rtol=1e-10,atol=1e-9)


def test_root_adjoint_weighted_trace_and_rhs_pairing(op):
    z=zero_tree(op)
    z[""][1]=np.eye(2)
    y=np.zeros_like(op.target)
    h=op.adjoint((z,y))
    for f in h.values():
        for j,v in f.items():
            np.testing.assert_allclose(v,np.eye(len(v))*(j+1)/32,atol=1e-12)
    assert pairing((z,y),op.rhs())==2
    assert tree_pairing(uniform_bypass(),h)==pytest.approx(2)


def test_shared_switch_adjoint(op):
    z=zero_tree(op)
    y=op.target.copy()
    h=op.adjoint((z,y))
    for o in ORDER_TYPES:
        ref=[p.adjoint(v) for p,v in zip(op.operators[o],y)]
        for j in h[o]:
            np.testing.assert_allclose(h[o][j],sum(f[j//2] for f in ref),atol=1e-12)


def test_invalid_dual_and_leaf(op):
    z,y=op.rhs()
    with pytest.raises(ValueError):op.adjoint((z,np.zeros((1,16,16))))
    bad=y.copy();bad[0,0,1]+=1
    with pytest.raises(ValueError):op.adjoint((z,bad))
    z.pop("")
    with pytest.raises(ValueError):op.adjoint((z,y))
    x=empty_leaves();x.pop("ABAB")
    with pytest.raises(ValueError):op.forward(x)
