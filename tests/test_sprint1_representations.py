"""Sprint 1: independently test the science-facing PTM/Bloch contracts."""
import numpy as np
import pytest
from qclab.channels import (
    I2, X, Y, Z, H, Choi, unitary, depolarizing, noisy_unitary,
    choi_from_kraus, apply_choi, is_cptp,
)
from qclab.representations import (
    pauli_transfer_matrix, bloch_action, bloch_from_density,
    density_from_bloch, unitary_from_axis_angle,
    matrix_to_hermitian_coordinates, hermitian_coordinates_to_matrix,
)


def test_pauli_transfer_identity_x_hadamard():
    np.testing.assert_allclose(pauli_transfer_matrix(unitary(I2)), np.eye(4), atol=1e-13)
    np.testing.assert_allclose(pauli_transfer_matrix(unitary(X)), np.diag([1,1,-1,-1]), atol=1e-13)
    expected = np.array([[1,0,0,0],[0,0,0,1],[0,0,-1,0],[0,1,0,0]])
    np.testing.assert_allclose(pauli_transfer_matrix(unitary(H)), expected, atol=1e-13)


@pytest.mark.parametrize('eta', [0.,.25,.5,.9,1.])
def test_noisy_unitary_bloch_contract(eta):
    a=noisy_unitary(H,eta)
    expected=(1-eta)*pauli_transfer_matrix(unitary(H))[1:,1:]
    ptm=pauli_transfer_matrix(a)
    np.testing.assert_allclose(ptm[0],[1,0,0,0],atol=1e-12)
    np.testing.assert_allclose(ptm[1:,0],0,atol=1e-12)
    np.testing.assert_allclose(ptm[1:,1:],expected,atol=1e-12)
    r=np.array([.31,.12,.6])
    np.testing.assert_allclose(bloch_action(a,r),expected@r,atol=1e-12)


def test_bloch_affine_nonunital_amplitude_damping():
    gamma=.3
    k0=np.diag([1,np.sqrt(1-gamma)]).astype(complex)
    k1=np.array([[0,np.sqrt(gamma)],[0,0]],dtype=complex)
    channel=choi_from_kraus([k0,k1])
    assert is_cptp(channel)
    t=pauli_transfer_matrix(channel)
    np.testing.assert_allclose(t[1:,0],[0,0,gamma],atol=1e-12)
    np.testing.assert_allclose(t[1:,1:],np.diag([np.sqrt(1-gamma),np.sqrt(1-gamma),1-gamma]),atol=1e-12)
    np.testing.assert_allclose(bloch_action(channel,[0,0,0]),[0,0,gamma],atol=1e-12)


def test_bloch_state_roundtrip_and_physical_validation():
    for r in ([0,0,0],[1,0,0],[.2,-.3,.7]):
        np.testing.assert_allclose(bloch_from_density(density_from_bloch(r)),r,atol=1e-12)
    with pytest.raises(ValueError,match='outside physical'):
        density_from_bloch([0,0,2])
    with pytest.raises(ValueError,match='Hermitian'):
        bloch_from_density([[.5,1],[0,.5]])
    with pytest.raises(ValueError,match='trace'):
        bloch_from_density(np.eye(2))
    with pytest.raises(ValueError,match='positive semidefinite'):
        bloch_from_density(np.diag([1.2,-.2]))
    with pytest.raises(ValueError,match='CPTP'):
        bloch_action(Choi(-np.eye(4),'a','b',2,2),[0,0,1])


def test_axis_angle_lift_matches_geometric_rotation():
    u=unitary_from_axis_angle([0,0,4],np.pi/2)
    np.testing.assert_allclose(bloch_action(unitary(u),[1,0,0]),[0,1,0],atol=1e-12)
    np.testing.assert_allclose(u.conj().T@u,I2,atol=1e-12)
    with pytest.raises(ValueError,match='cannot be zero'):
        unitary_from_axis_angle([0,0,0],1)
    with pytest.raises(ValueError,match='Finite'):
        unitary_from_axis_angle([0,0,1],float('nan'))


def test_hermitian_coordinates_canonical_roundtrip_and_rejections():
    matrices=[np.array([[.7,1j],[-1j,.3]],complex),noisy_unitary(H,.36).data]
    for matrix in matrices:
        coords=matrix_to_hermitian_coordinates(matrix)
        assert coords.shape==(matrix.shape[0]**2,)
        np.testing.assert_allclose(hermitian_coordinates_to_matrix(coords),matrix,atol=1e-12)
    with pytest.raises(ValueError,match='only defined'):
        matrix_to_hermitian_coordinates(np.array([[0,1],[0,0]]))
    with pytest.raises(ValueError,match='perfect-square'):
        hermitian_coordinates_to_matrix(np.array([1,2,3]))


def test_phase_invariance_and_choi_ptm_consistency():
    u=unitary_from_axis_angle([1,2,3],.7)
    np.testing.assert_allclose(pauli_transfer_matrix(unitary(u)),
                               pauli_transfer_matrix(unitary(np.exp(1.23j)*u)),atol=1e-12)
    channel=noisy_unitary(u,.4)
    ptm=pauli_transfer_matrix(channel)
    for r in ([0,0,0],[0,1,0],[.25,.4,-.1]):
        predicted=ptm@np.r_[1,np.asarray(r)]
        actual=apply_choi(channel,density_from_bloch(r))
        np.testing.assert_allclose(bloch_from_density(actual),predicted[1:],atol=1e-12)


def test_unitary_channel_rejects_nonunitary_inputs():
    from qclab.channels import channel_to_choi, choi_to_channel, compose_channels
    with pytest.raises(ValueError, match='unitary'):
        unitary(2*I2)
    with pytest.raises(ValueError, match='unitary'):
        unitary(np.ones((2,3)))
    j=channel_to_choi([H],input_label='a',output_label='link')
    recovered=choi_to_channel(j)
    np.testing.assert_allclose(channel_to_choi(recovered).data,j.data,atol=1e-12)
    linked=compose_channels(j,unitary(X).relabel('link','b'),output_label='b')
    np.testing.assert_allclose(linked.data,channel_to_choi([X@H]).data,atol=1e-12)
