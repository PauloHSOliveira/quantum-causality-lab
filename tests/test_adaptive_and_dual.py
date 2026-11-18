import numpy as np
import pytest
from qclab.channels import (
 Choi,I2,X,H,Z,unitary,noisy_unitary,is_cptp,
 adaptive_four_slot,apply_choi,apply_kraus,choi_from_kraus,
)
from qclab.validation import verify_psd_farkas_certificate


def test_adaptive_fixture_is_cptp():
    output=adaptive_four_slot(unitary(X),unitary(H),noisy_unitary(Z,.5),unitary(I2))
    assert is_cptp(output)


def test_adaptive_multilinearity_each_slot_with_signed_coefficients():
    ops=[unitary(I2),unitary(X),unitary(H),unitary(Z)]
    alt=[unitary(Z),unitary(H),unitary(I2),unitary(X)]
    a,b=1.4,-.4
    for slot in range(4):
        mixed=Choi(a*ops[slot].data+b*alt[slot].data,'slot.in','slot.out',2,2)
        combined=list(ops); combined[slot]=mixed
        first=list(ops); first[slot]=ops[slot]
        second=list(ops); second[slot]=alt[slot]
        actual=adaptive_four_slot(*combined)
        expected=a*adaptive_four_slot(*first).data+b*adaptive_four_slot(*second).data
        np.testing.assert_allclose(actual.data,expected,atol=1e-11)


def test_adaptive_diagonal_repeated_channels_not_generally_affine():
    a0=unitary(I2);a1=unitary(X); b0=unitary(H);b1=unitary(Z)
    p=.26
    A=Choi((1-p)*a0.data+p*a1.data,'A.in','A.out',2,2)
    actual=adaptive_four_slot(A,A,b0,b1).data
    expected_affine=((1-p)*adaptive_four_slot(a0,a0,b0,b1).data+
                         p*adaptive_four_slot(a1,a1,b0,b1).data)
    assert np.linalg.norm(actual-expected_affine)>1e-3


def test_toy_farkas_infeasible_tr_x_minus_one():
    # A(X)=tr X; b=-1; K=PSD_2; y=1 gives A*(y)=I >=0, <b,y>=-1.
    out=verify_psd_farkas_certificate(b=np.array([-1.]),y=np.array([1.]),
                                       adjoint_blocks=[np.eye(2)])
    assert out['valid'] and out['margin_b_dot_y']==-1.0


def test_toy_farkas_does_not_prove_feasible_problem_infeasible():
    out=verify_psd_farkas_certificate(b=np.array([1.]),y=np.array([1.]),
                                       adjoint_blocks=[np.eye(2)])
    assert not out['valid']
