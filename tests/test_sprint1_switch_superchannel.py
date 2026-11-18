import numpy as np
import pytest
from qclab.channels import (
    I2, X, Y, Z, H, choi_from_kraus, kraus_from_choi, unitary,
    noisy_unitary, depolarizing, switch_choi, is_cptp, apply_choi,
)
from qclab.superchannels import simulate_switch_with_known_channel, superchannel_apply
from qclab.distances import half_diamond_unitary_vs_depolarizing, diamond_distance_half


@pytest.mark.parametrize('kind', ['identity','unitary','noisy','depolarizing','damping'])
def test_exact_known_channel_switch_uses_one_unknown_query(kind):
    unknown=noisy_unitary(H,.38,name='unknown')
    if kind=='identity':
        known=unitary(I2)
    elif kind=='unitary':
        known=unitary(X)
    elif kind=='noisy':
        known=noisy_unitary(Z,.4)
    elif kind=='depolarizing':
        known=depolarizing()
    else:
        gamma=.2
        known=choi_from_kraus([np.diag([1,np.sqrt(1-gamma)]),
                              np.array([[0,np.sqrt(gamma)],[0,0]])])
    simulated=simulate_switch_with_known_channel(unknown,known)
    target=switch_choi(unknown,known)
    assert is_cptp(simulated)
    np.testing.assert_allclose(simulated.data,target.data,atol=2e-10)
    # Same channel as complete supermap: equality of Choi ensures reference safety.
    control=np.array([1, 1j])/np.sqrt(2)
    target_state=np.array([np.sqrt(.6),np.sqrt(.4)])
    psi=np.kron(control,target_state)
    rho=np.outer(psi,psi.conj())
    np.testing.assert_allclose(apply_choi(simulated,rho),apply_choi(target,rho),atol=2e-10)


def test_known_channel_switch_rejects_nondeterministic_map():
    not_tp=choi_from_kraus([.5*I2])
    with pytest.raises(ValueError,match='CPTP'):
        simulate_switch_with_known_channel(unitary(X),not_tp)


def test_serial_one_slot_superchannel_with_known_pre_and_post():
    pre=unitary(H)
    unknown=noisy_unitary(X,.3)
    post=unitary(Z)
    result=superchannel_apply(pre,unknown,post)
    reference=choi_from_kraus([Z@k@H for k in kraus_from_choi(unknown)],
                              'external.in','external.out')
    assert is_cptp(result)
    np.testing.assert_allclose(result.data,reference.data,atol=1e-11)


def test_kraus_basis_mixing_does_not_change_switch():
    a0=np.diag([1,np.sqrt(.66)]).astype(complex)
    a1=np.array([[0,np.sqrt(.34)],[0,0]],complex)
    mixing=np.array([[1,1j],[1j,1]],complex)/np.sqrt(2)
    mixed=[mixing[i,0]*a0+mixing[i,1]*a1 for i in range(2)]
    np.testing.assert_allclose(choi_from_kraus([a0,a1]).data,
                               choi_from_kraus(mixed).data,atol=1e-12)
    from qclab.channels import switch_kraus
    left=choi_from_kraus(switch_kraus([a0,a1],[H]),'CT.in','CT.out')
    right=choi_from_kraus(switch_kraus(mixed,[H]),'CT.in','CT.out')
    np.testing.assert_allclose(left.data,right.data,atol=1e-12)


def test_reference_half_diamond_and_optional_solver_contract():
    assert half_diamond_unitary_vs_depolarizing(2)==pytest.approx(.75)
    assert half_diamond_unitary_vs_depolarizing(3)==pytest.approx(8/9)
    with pytest.raises(ValueError,match='at least 2'):
        half_diamond_unitary_vs_depolarizing(1)
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='Optional SDP backend'):
            diamond_distance_half(unitary(I2),depolarizing())
    else:
        estimate=diamond_distance_half(unitary(I2),depolarizing())
        assert estimate.half_diamond==pytest.approx(.75,abs=2e-5)
        assert estimate.evidence=='UNVERIFIED_NUMERIC'


def test_known_channel_switch_for_qutrit_and_arbitrary_reference():
    # Complete equality at the channel level (Choi), not just one prepared state.
    omega=np.exp(2j*np.pi/3)
    u=np.diag([1,omega,omega*omega])
    unknown=unitary(u)
    known=depolarizing(d=3)
    constructed=simulate_switch_with_known_channel(unknown,known)
    oracle=switch_choi(unknown,known)
    assert is_cptp(constructed)
    assert constructed.d_in==6 and constructed.d_out==6
    np.testing.assert_allclose(constructed.data,oracle.data,atol=2e-10)


def test_superchannel_rejects_nondeterministic_pre():
    from qclab.channels import choi_from_kraus
    with pytest.raises(ValueError,match='CPTP'):
        superchannel_apply(choi_from_kraus([.5*I2]),unitary(X),unitary(H))


def test_half_diamond_rejects_dimension_mismatch():
    with pytest.raises(ValueError,match='dimensions must match'):
        diamond_distance_half(unitary(I2),depolarizing(3))
