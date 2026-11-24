"""S5.2: homogeneous causal map and global trace-slice oracle regressions."""
import numpy as np
import pytest
from scipy.linalg import block_diag
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_su2_fo4_causal import causal_rhs, hs, zero
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks
from qclab.qcs01_mix_cone import (
    trace_budget, physical_trace, homogeneous_causal_map,
    homogeneous_causal_adjoint, global_spectral_floor,
    mix_spectral_floor, mix_trace_audit, uniform_bypass,
)


def random_hermitian(template,rng):
    out={}
    for j,v in template.items():
        a=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
        out[j]=(a+a.conj().T)/2
    return out


@pytest.mark.parametrize("n",[1,2,4])
def test_homogeneous_adjoint(n):
    rng=np.random.default_rng(520+n)
    x=random_hermitian(zero(2*n+2,2),rng)
    y=tuple(random_hermitian(b,rng) for b in causal_rhs(n_slots=n))
    dx=homogeneous_causal_map(x,n_slots=n)
    lhs=sum(hs(z,w).real for z,w in zip(y,dx))
    rhs=hs(homogeneous_causal_adjoint(y,n_slots=n),x).real
    np.testing.assert_allclose(lhs,rhs,rtol=1e-11,atol=1e-9)


@pytest.mark.parametrize("p",[0.,.125,1.])
def test_subnormalized_causal_comb(p):
    x={2*j:p*v for j,v in coherent_control_bypass_blocks(4).items()}
    assert physical_trace(x)==pytest.approx(64*p,abs=1e-10)
    d=homogeneous_causal_map(x)
    assert max(np.linalg.norm(v) for s in d for v in s.values())<1e-10


def test_homogeneous_linearity():
    rng=np.random.default_rng(521)
    x=random_hermitian(zero(6,2),rng)
    y=random_hermitian(zero(6,2),rng)
    a=homogeneous_causal_map(x,n_slots=2)
    b=homogeneous_causal_map(y,n_slots=2)
    d=homogeneous_causal_map({j:2*x[j]-3*y[j] for j in x},n_slots=2)
    for u,v,w in zip(a,b,d):
        for j in w:
            np.testing.assert_allclose(w[j],2*u[j]-3*v[j],atol=1e-10)


def test_global_floor_dense_reference():
    rng=np.random.default_rng(522)
    h={o:random_hermitian({0:np.zeros((2,2)),2:np.zeros((3,3))},rng)
       for o in ORDER_TYPES}
    f,floors,x=global_spectral_floor(h,trace=64)
    dense=block_diag(*(h[o][j]/(j+1) for o in ORDER_TYPES for j in (0,2)))
    assert f==pytest.approx(np.linalg.eigvalsh(dense).min(),abs=1e-12)
    assert min(v for b in floors.values() for v in b.values())==f
    assert sum((j+1)*np.trace(v).real for b in x.values() for j,v in b.items())==pytest.approx(64)
    assert sum(hs(h[o],x[o]).real for o in h)==pytest.approx(64*f,abs=1e-10)
    assert sum(np.linalg.norm(v)>1e-10 for b in x.values() for v in b.values())==1
    assert all(np.linalg.eigvalsh(v).min()>=-1e-12 for b in x.values() for v in b.values())


def test_global_oracle_uses_irrep_weights():
    # Raw eigenvalue -6 loses to -3 after division by the irrep dimension 5.
    h={"AABB":{4:np.array([[-6.]])},"ABAB":{0:np.array([[-3.]])}}
    f,_,x=global_spectral_floor(h,trace=64)
    assert f==-3
    assert x["ABAB"][0][0,0]==64
    assert x["AABB"][4][0,0]==0


def test_uniform_mixture_is_causal_not_six_normalized_combs():
    x=uniform_bypass()
    result=mix_trace_audit(x)
    assert result["valid_numeric"]
    assert result["rigorous_certificate"] is False
    assert result["trace"]==pytest.approx(64)
    assert all(p==pytest.approx(1/6) for p in result["branch_weights"].values())
    for b in x.values():
        assert max(np.linalg.norm(v) for s in homogeneous_causal_map(b) for v in s.values())<1e-10
    wrong={o:{j:6*v for j,v in b.items()} for o,b in x.items()}
    assert not mix_trace_audit(wrong)["valid_numeric"]


def test_full_oracle_selects_single_order_and_sector():
    h={o:zero(10,2) for o in ORDER_TYPES}
    h["BAAB"][10][0,0]=-22
    f,_,x=mix_spectral_floor(h)
    assert f==pytest.approx(-2)
    assert x["BAAB"][10][0,0]==pytest.approx(64/11)
    result=mix_trace_audit(x)
    assert result["valid_numeric"]
    assert result["branch_weights"]["BAAB"]==pytest.approx(1)


def test_reject_missing_order():
    with pytest.raises(ValueError):
        mix_spectral_floor({"ABAB":zero(10,2)})


def test_reject_nonhermitian_slack():
    with pytest.raises(ValueError):
        global_spectral_floor({"ABAB":{0:np.array([[0,1],[0,0]])}})
