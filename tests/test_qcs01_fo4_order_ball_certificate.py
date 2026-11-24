"""S4.29: distinguish chronological slot bindings and cross-check FO4 link."""
import numpy as np
import pytest

pytest.importorskip("flint")
from flint import acb_mat, ctx
from qclab.qcs01_fo4_preflight import ORDER_TYPES, bind_repeated_chois
from qclab.qcs01_fo4_order_ball_certificate import ordered_slot_product
from qclab.qcs01_fo4_ball_certificate import (
    exact_quaternion_lifts, choi, matrix, _mid_numpy, sector_matrices,
    gram_adjoint, contract_external,
)
from qclab.qcs01_su2_reduced import link_kernel, link_adjoint


@pytest.fixture(autouse=True)
def precision():
    old = ctx.prec
    ctx.prec = 96
    yield
    ctx.prec = old


@pytest.mark.parametrize("order", ORDER_TYPES)
def test_slot_order_exact(order):
    a, b = acb_mat([[1,2],[3,4]]), acb_mat([[5,6],[7,8]])
    ref = np.ones((1,1), dtype=complex)
    for label in order:
        ref = np.kron(ref, _mid_numpy(a if label=="A" else b))
    np.testing.assert_array_equal(_mid_numpy(ordered_slot_product(order,a,b)),ref)


def test_wrong_order_rejected():
    a = acb_mat([[1]])
    with pytest.raises(ValueError):
        ordered_slot_product("AAAA",a,a)


@pytest.mark.parametrize("order", ["AABB","ABAB","ABBA"])
def test_four_slot_link_adjoint_all_sectors(order):
    q = exact_quaternion_lifts()
    a,b = choi(q[11]),choi(q[24])
    rng = np.random.default_rng(429)
    y = rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    y = (y+y.conj().T)/2
    slots = bind_repeated_chois(order,_mid_numpy(a),_mid_numpy(b))
    ref = link_adjoint(y,link_kernel(slots,n_slots=4),n_slots=4)
    k = ordered_slot_product(order,a,b).conjugate()
    for j,v in ref.items():
        fs = sector_matrices(10,2*j)
        m = v.shape[0]//4
        got = contract_external(gram_adjoint(fs,k),matrix(y),m)
        np.testing.assert_allclose(_mid_numpy(got),v,rtol=0,atol=2e-10)
