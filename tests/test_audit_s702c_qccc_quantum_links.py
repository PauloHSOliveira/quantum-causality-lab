"""Kraus and dense physical contraction reference checks."""
from pathlib import Path
import sys
import pytest

pytest.importorskip("flint")
from flint import acb,acb_mat,ctx
from qclab.qcs01_reference_spin_ladder import ladder_columns,path_inventory
from qclab.qcs01_reference_quantum_links import (
    dagger,kraus_half_noise,choi_from_kraus,switch_kraus,switch_choi,
    slot_tensor,packed_columns,link_adjoint,
)
from qclab.qcs01_fo4_ball_certificate import exact_quaternion_lifts,choi,switch_target
from qclab.qcs01_fo4_order_ball_certificate import ordered_slot_product

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s702c_qccc_quantum_links import check_tp
from audit_s702b_qccc_causal_coefficients import compare_family,fixture


@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec
    ctx.prec=96
    yield
    ctx.prec=old


@pytest.mark.parametrize("i,j",[(0,34),(3,21)])
def test_kraus_switch_and_tp(i,j):
    q=exact_quaternion_lifts()
    a,b=kraus_half_noise(q[i]),kraus_half_noise(q[j])
    assert len(a)==len(b)==5
    assert len(tuple(switch_kraus(a,b)))==25
    assert check_tp(a,2)==4
    assert check_tp(b,2)==4
    assert check_tp(tuple(switch_kraus(a,b)),4)==16
    compare_family({0:choi_from_kraus(a)},{0:choi(q[i])})
    compare_family({0:choi_from_kraus(b)},{0:choi(q[j])})
    compare_family({0:switch_choi(a,b)},{0:switch_target(choi(q[i]),choi(q[j]))})


@pytest.mark.parametrize("j",[0,2,4])
def test_dense_physical_compression(j):
    # One-slot fixture: form the entire physical Y tensor K and
    # compress directly. Both factors have complex off-diagonals.
    n=4
    m=len(path_inventory(n)[j])
    y=fixture({0:tuple(range(4))},2,17)[0]
    k=fixture({0:tuple(range(2))},1,23)[0]
    fs=packed_columns(n,j,ladder_columns(n))
    actual=link_adjoint(fs,k,y,m)
    physical=acb_mat(64,64,[y[r//4,s//4]*k[r%4,s%4]
                            for r in range(64) for s in range(64)])
    expected=acb_mat(4*m,4*m)
    for f in fs:
        v=acb_mat(64,4*m)
        for ci in range(2):
            for co in range(2):
                c=2*ci+co
                for ti in range(2):
                    for to in range(2):
                        p=2*ti+to
                        ext=((2*ci+ti)*2+co)*2+to
                        for slot in range(4):
                            for a in range(m):
                                v[4*ext+slot,c*m+a]=f[slot,p*m+a]
        expected=expected+dagger(v)*(physical*v)
    compare_family({j:actual},{j:expected})


@pytest.mark.parametrize("order",["AABB","BABA"])
def test_chronological_slot_product(order):
    q=exact_quaternion_lifts()
    a,b=choi_from_kraus(kraus_half_noise(q[3])),choi_from_kraus(kraus_half_noise(q[21]))
    compare_family({0:slot_tensor(order,a,b)},
                   {0:ordered_slot_product(order,choi(q[3]),choi(q[21])).conjugate()})


def test_invalid_order():
    with pytest.raises(ValueError,match="four slots"):
        slot_tensor("AAAA",acb_mat([[1]]),acb_mat([[1]]))
