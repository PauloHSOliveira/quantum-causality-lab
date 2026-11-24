"""S7.3 alternate causal assembly and independent positivity gate."""
import numpy as np
import pytest

pytest.importorskip("flint")
from flint import arb,acb,acb_mat,ctx
from qclab.qcs01_reference_certificate import (
    ORDERS,exact_matrix,chain_adjoint,positivity,certificate_status,
)
from qclab.qcs01_reference_spin_ladder import path_inventory
from qclab.qcs01_qccc_causal import rhs
from qclab.qcs01_qccc_ball_certificate import convert_tree,adaptive_adjoint_ball


@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec
    ctx.prec=96
    yield
    ctx.prec=old


@pytest.mark.parametrize("a,b,order",[(1,0,"A"),(1,1,"AB"),(2,1,"ABA")])
def test_actual_chain_formula_small(a,b,order):
    rng=np.random.default_rng(703+a*10+b)
    z=rhs(a,b)
    for family in z.values():
        for j,v in family.items():
            x=rng.integers(-9,10,size=v.shape)+1j*rng.integers(-9,10,size=v.shape)
            family[j]=(x+x.conj().T)/16
    tree=convert_tree(z,a,b)
    ref=chain_adjoint({h:{j:exact_matrix(v) for j,v in f.items()} for h,f in z.items()},order)
    old=adaptive_adjoint_ball(tree,a,b)[order]
    assert set(ref)==set(old)
    for j,v in ref.items():
        diff=v-old[j]
        for i in range(v.nrows()):
            for k in range(v.ncols()):
                x=diff[i,k]
                assert x.real.lower()<=0<=x.real.upper()
                assert x.imag.lower()<=0<=x.imag.upper()
                assert x.abs_upper()<arb(1)/2**45


def test_complex_positive_matrix():
    a=acb_mat([[2,acb(0,1)],[acb(0,-1),2]])
    r=positivity(a,arb(1)/2)
    assert r["positive_verified"]
    assert int(r["positivity_gap_lower"]["mantissa"])>0


@pytest.mark.parametrize("a,shift",[(acb_mat([[1,2],[2,1]]),0),(acb_mat([[1]]),1)])
def test_nonpositive_rejected(a,shift):
    assert not positivity(a,arb(shift))["positive_verified"]


def test_bad_float_proposal_cannot_fake_positivity(monkeypatch):
    monkeypatch.setattr(np.linalg,"cholesky",lambda a:np.eye(a.shape[0]))
    assert not positivity(acb_mat([[-1]]),arb(0))["positive_verified"]


def test_bad_float_proposal_can_only_fail(monkeypatch):
    monkeypatch.setattr(np.linalg,"cholesky",lambda a:np.eye(a.shape[0]))
    assert not positivity(acb_mat([[3]]),arb(0))["positive_verified"]


def rows(orders):
    return [{"order":o,"twice_spin":j,"dimension":4*len(pp),"positive_verified":True}
            for o in orders for j,pp in path_inventory(10).items()]


def test_partial_not_exclusion():
    assert certificate_status(("ABAB",),rows(("ABAB",)),arb(1))==("PARTIAL_REFERENCE_PSD_PASS",False)


def test_full_gate_requires_margin_and_every_sector():
    r=rows(ORDERS)
    assert certificate_status(ORDERS,r,arb(1))==("QCCC_REFERENCE_EXCLUSION_CERTIFIED",True)
    assert certificate_status(ORDERS,r,arb(0))[1] is False
    r[-1]["positive_verified"]=False
    assert certificate_status(ORDERS,r,arb(1))[1] is False


def test_missing_sector_rejected():
    with pytest.raises(ValueError,match="inventory"):
        certificate_status(ORDERS,rows(ORDERS)[:-1],arb(1))
