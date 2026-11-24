"""Regression fixtures for independent spin-ladder reconstruction."""
from pathlib import Path
import sys
import pytest

pytest.importorskip("flint")
from flint import arb,ctx
from qclab.qcs01_reference_spin_ladder import ladder_columns,lower,physical_column_reference,path_inventory

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s702a_qccc_schur_basis import audit_size,compare_scalar,compare_column


@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec
    ctx.prec=96
    yield
    ctx.prec=old


@pytest.mark.parametrize("n",[1,2,3,4,6])
def test_basis_columns(n):
    r=audit_size(n)
    assert r["columns"]==2**n
    assert r["standard_coordinates_checked"]==4**n
    assert r["physical_coordinates_checked"]==4**n


def test_singlet_phase():
    v=ladder_columns(2)[(1,0),0]
    compare_column(v,{1:-arb(1)/arb(2).sqrt(),2:arb(1)/arb(2).sqrt()},4)
    compare_column(lower(v,2),{},4)


def test_full_small_gram():
    cols=list(ladder_columns(4).values())
    for i,u in enumerate(cols):
        for j,v in enumerate(cols):
            inner=sum((u[k]*v[k] for k in set(u)&set(v)),arb(0))
            compare_scalar(inner,arb(int(i==j)))


def test_physical_pseudoreality_sign():
    v=physical_column_reference({0:arb(1),2:arb(2)},2)
    compare_column(v,{2:arb(1),0:arb(-2)},4)


def test_disjoint_coefficient_rejected():
    with pytest.raises(ValueError,match="Disjoint"):
        compare_scalar(arb(0),arb(1))


def test_invalid_spin_inventory():
    with pytest.raises(ValueError):path_inventory(11)


def test_lower_branch_triplet_parent_phase():
    v=ladder_columns(3)[(1,2,1),1]
    compare_column(v,{1:-(arb(2)/3).sqrt(),2:arb(1)/arb(6).sqrt(),
                      4:arb(1)/arb(6).sqrt()},8)


def test_inherited_singlet_phase():
    v=ladder_columns(3)[(1,0,1),1]
    compare_column(v,{2:-arb(1)/arb(2).sqrt(),4:arb(1)/arb(2).sqrt()},8)
