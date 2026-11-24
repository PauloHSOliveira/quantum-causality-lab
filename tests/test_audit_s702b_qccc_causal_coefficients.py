"""Small analytic and interval fixtures for causal coefficient review."""
from pathlib import Path
import sys
import pytest

pytest.importorskip("flint")
from flint import arb,acb_mat,ctx
from qclab.qcs01_reference_causal_coefficients import coefficients,reference_adjoints
from qclab.qcs01_reference_spin_ladder import path_inventory

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s702b_qccc_causal_coefficients import audit_size,fixture,compare_family,compare_scalar
from qclab.qcs01_fo4_ball_certificate import trace_adjoint,identity_adjoint


@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec
    ctx.prec=96
    yield
    ctx.prec=old


@pytest.mark.parametrize("n",[2,3,4,6])
def test_coefficient_inventory(n):
    row=audit_size(n)
    assert row["trace_coefficients_checked"]>0
    assert row["identity_coefficients_checked"]==row["trace_coefficients_checked"]
    assert row["trace_matrix_entries_checked"]>0
    assert row["identity_matrix_entries_checked"]>0


def test_two_spin_analytic_weights():
    _,_,w=coefficients(2)
    for path,t in (((1,0),arb(1)/2),((1,2),arb(3)/2)):
        compare_scalar(w[path][0],t)
        compare_scalar(w[path][1],arb(1))


def test_trace_final_control():
    n=4
    y=fixture(path_inventory(n-1),1,1)
    z=fixture(path_inventory(n),1,2)
    t,i=reference_adjoints(n,y,z,controls=2,trace_control=True)
    assert compare_family(t,trace_adjoint(y,n,2,True))>0
    assert compare_family(i,identity_adjoint(z,n-1))>0


def test_reject_matrix_difference():
    with pytest.raises(ValueError,match="entry"):
        compare_family({1:acb_mat([[1]])},{1:acb_mat([[0]])})


def test_reject_missing_sector():
    with pytest.raises(ValueError,match="inventory"):
        compare_family({1:acb_mat([[1]])},{})
