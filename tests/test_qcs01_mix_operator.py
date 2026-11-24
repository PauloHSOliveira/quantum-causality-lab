"""S5.3 regressions, full four-slot links at three frozen orbit pairs, including unequal channels."""
from pathlib import Path
import numpy as np
import pytest
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_su2_fo4_causal import zero, hs, causal_rhs
from qclab.qcs01_mix_cone import uniform_bypass, homogeneous_causal_map
from qclab.qcs01_mix_operator import build_mix_operator, cache_capacity, pairing

ROOT=Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def op():
    return build_mix_operator(ROOT,pair_count=3,cache_limit_mib=128)


def zeros():
    return {o:zero(10,2) for o in ORDER_TYPES}


def herm_random(template,rng):
    a=rng.normal(size=template.shape)+1j*rng.normal(size=template.shape)
    return (a+a.conj().T)/2


def test_cache_budget():
    cap=cache_capacity(8,384)
    assert cap["kernel_payload_bytes"]==206389248
    assert cap["within_budget"]
    assert not cap["hard_rss_limit"]
    assert not cache_capacity(77,384)["within_budget"]
    with pytest.raises(MemoryError):
        build_mix_operator(ROOT,pair_count=8,cache_limit_mib=1)


def test_measured_payload(op):
    assert op.kernel_bytes==cache_capacity(3,128)["kernel_payload_bytes"]
    assert len(op.pairs)==3
    assert any(a!=b for a,b in op.pairs)
    assert set(op.operators)==set(ORDER_TYPES)
    assert not op.target.flags.writeable


def test_zero_forward_and_single_target(op):
    c,s=op.forward(zeros())
    assert not np.any(s)
    assert all(not np.any(v) for b in c.values() for stage in b for v in stage.values())
    c,r=op.residual(zeros())
    np.testing.assert_array_equal(r,-op.target)
    assert pairing(op.rhs(),op.rhs())==pytest.approx(np.vdot(op.target,op.target).real)


@pytest.mark.parametrize("order",ORDER_TYPES)
def test_single_branch_link(op,order):
    x=zeros()
    b=uniform_bypass()[order]
    x[order]={j:6*v for j,v in b.items()}
    c,s=op.forward(x)
    expected=np.stack([p.forward({j//2:v for j,v in x[order].items()})
                       for p in op.operators[order]])
    np.testing.assert_allclose(s,expected,atol=1e-12)
    assert max(np.linalg.norm(v) for family in c.values() for stage in family for v in stage.values())<1e-10


def test_weighted_mixture(op):
    x=uniform_bypass()
    weights=np.array([0.,.1,.2,.3,.4,0.])
    x={o:{j:6*p*v for j,v in x[o].items()} for o,p in zip(ORDER_TYPES,weights)}
    c,s=op.forward(x)
    reference=sum(np.stack([p.forward({j//2:v for j,v in x[o].items()})
                             for p in op.operators[o]]) for o in ORDER_TYPES)
    np.testing.assert_allclose(s,reference,atol=1e-12)
    np.testing.assert_allclose(op.residual(x)[1],reference-op.target,atol=1e-12)


def test_joint_adjoint(op):
    rng=np.random.default_rng(503)
    x={o:{j:herm_random(v,rng)/100 for j,v in zero(10,2).items()} for o in ORDER_TYPES}
    z={o:tuple({j:herm_random(v,rng) for j,v in stage.items()}
               for stage in causal_rhs()) for o in ORDER_TYPES}
    y=np.stack([herm_random(v,rng) for v in op.target])
    h=op.adjoint((z,y))
    lhs=pairing(op.forward(x),(z,y))
    rhs=sum(hs(x[o],h[o]).real for o in ORDER_TYPES)
    np.testing.assert_allclose(lhs,rhs,rtol=1e-10,atol=1e-9)


def test_shared_switch_adjoint(op):
    z={o:tuple({j:np.zeros_like(v) for j,v in stage.items()}
               for stage in causal_rhs()) for o in ORDER_TYPES}
    y=op.target.copy()
    h=op.adjoint((z,y))
    for o in ORDER_TYPES:
        ref=[p.adjoint(v) for p,v in zip(op.operators[o],y)]
        for j in h[o]:
            np.testing.assert_allclose(h[o][j],sum(b[j//2] for b in ref),atol=1e-12)


def test_reject_wrong_dual_shape(op):
    z=op.rhs()[0]
    with pytest.raises(ValueError):
        op.adjoint((z,np.zeros((6,3,16,16))))
