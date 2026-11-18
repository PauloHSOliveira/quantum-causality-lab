"""Sprint 2: exact basis, group frame, rigorous reconstruction bound, API contracts."""
from __future__ import annotations
from fractions import Fraction
import math

import numpy as np
import pytest
from qclab.basis import (
    FROZEN_SELECTION, BASIS_ID, SQRT5_LOWER, SQRT5_UPPER,
    exact_basis_data, exact_gaussian_pivots, group_frame_coefficients,
    independent_rotation_coefficients, conditioner, rigorous_kappa_bound,
    selection_manifest, selection_sha256, q5_matrix_float,
    q5_real_upper, sqrt_upper,
)
from qclab.exact import Q5, rotations_icosahedron, two_copy_coordinates, pivot_columns_mod
from qclab.certificates import determinant_mod
from qclab.representations import unitary_from_axis_angle, pauli_transfer_matrix
from qclab.channels import unitary, depolarizing


@pytest.fixture(scope='module')
def basis():
    return exact_basis_data()


def test_selection_frozen_and_hash(basis):
    assert len(FROZEN_SELECTION)==len(set(FROZEN_SELECTION))==35
    assert basis['selection']==list(FROZEN_SELECTION)
    assert basis['selection_sha256']=='87b029c74932768dc4fdaff8a8ceaf6f63e9da42bac8d32691b35572a9d6cd60'
    assert selection_sha256(basis['rotations']) == basis['selection_sha256']
    assert selection_manifest(basis['rotations'])['rotation_indices_zero_based_ordered']==list(FROZEN_SELECTION)


def test_exact_vs_modular_lexicographic_elimination(basis):
    cols=[two_copy_coordinates(g,eta=0) for g in basis['rotations']]
    assert exact_gaussian_pivots(cols) == pivot_columns_mod(cols,101,45)
    assert len(exact_gaussian_pivots(cols))==35


def test_certified_minor_and_denominators(basis):
    for certificate in basis['certificates']:
        assert certificate['nonzero_minor']
        assert certificate['denominators_coprime_to_p']
        assert len(certificate['row_indices'])==35
        assert len(certificate['column_indices'])==35
        assert certificate['minor_determinant_mod_p'] != 0
    assert set(basis['entry_denominators']).issubset({1,2,4,8,16,32,64})


def test_exact_all_sixty_reconstructed_from_canonical_basis(basis):
    rotations=basis['rotations']
    t=basis['transform']
    c=[two_copy_coordinates(g,eta=0) for g in rotations]
    for g in range(60):
        for i in (0,1,2,3,11,28,35,53,76,99):
            assert c[g][i] == sum(c[basis['selection'][j]][i]*t[j][g] for j in range(35))
    for i, selected_index in enumerate(basis['selection']):
        assert all(t[j][selected_index] == Q5(1 if i == j else 0) for j in range(35))


def test_rigorous_bound_from_exact_rational_intervals(basis):
    bound=rigorous_kappa_bound(basis['transform'])
    assert SQRT5_LOWER**2 < 5 < SQRT5_UPPER**2
    assert bound['group_coefficient_l2_squared']=='7/12'
    assert bound['rigorous_kappa0_integer_upper']==63
    assert Fraction(bound['rigorous_kappa0_upper_rational']) < 63
    assert Fraction(bound['rigorous_kappa0_upper_rational']) > 62
    assert bound['evidence_level']=='PROVEN_MATH'


def test_sqrt_rational_enclosures():
    assert sqrt_upper(Fraction(2))**2 > 2
    assert q5_real_upper(Q5(0,1)) >= SQRT5_UPPER
    with pytest.raises(ValueError,match='Negative'):
        sqrt_upper(Fraction(-1))


@pytest.mark.parametrize('angle,axis',[(0.,[0,0,1]),(.39,[1,2,3]),(1.4,[-2,1,4]),(2.9,[1,0,0])])
def test_full_group_frame_continuous_reconstruction(basis, angle, axis):
    R=pauli_transfer_matrix(unitary(unitary_from_axis_angle(axis,angle)))[1:,1:]
    group=[q5_matrix_float(g) for g in basis['rotations']]
    c=group_frame_coefficients(R,group)
    assert sum(x*x for x in c)==pytest.approx(35/60,abs=1e-12)
    group_coords=np.array([np.outer(np.r_[1,g.flatten()],np.r_[1,g.flatten()]).ravel() for g in group]).T
    expected=np.outer(np.r_[1,R.flatten()],np.r_[1,R.flatten()]).ravel()
    np.testing.assert_allclose(group_coords@c,expected,atol=2e-13)
    alphas=independent_rotation_coefficients(R,basis['rotations'],basis['transform'])
    selected_coords=group_coords[:,basis['selection']]
    np.testing.assert_allclose(selected_coords@alphas,expected,atol=2e-12)
    assert sum(abs(alphas)) < 63


@pytest.mark.parametrize('eta',[0.,.5,.9,.99])
def test_same_reconstruction_coordinates_for_noise_eta(basis, eta):
    R=pauli_transfer_matrix(unitary(unitary_from_axis_angle([1,2,3],.77)))[1:,1:]
    alphas=independent_rotation_coefficients(R,basis['rotations'],basis['transform'])
    t=1-eta
    v=np.r_[1,t*R.ravel()]
    expected=np.outer(v,v).ravel()
    sampled=np.array([np.array([float(q.a)+float(q.b)*math.sqrt(5) for q in two_copy_coordinates(g,Fraction(str(eta)))])
                      for g in basis['rotations']]).T
    np.testing.assert_allclose(sampled[:,basis['selection']]@alphas,expected,atol=1e-11)


def test_improved_conditioning_has_exact_rank(basis):
    rotations=basis['rotations']
    lex=pivot_columns_mod([two_copy_coordinates(g,eta=0) for g in rotations],101,45)
    assert conditioner(rotations,FROZEN_SELECTION,0)['condition_number'] < conditioner(rotations,lex,0)['condition_number']
    for eta in (0,.5,.9,.99):
        assert conditioner(rotations,FROZEN_SELECTION,eta)['rank_relative_1e-10']==35


def test_invalid_selection_rejected(basis):
    with pytest.raises(ValueError,match='35 distinct'):
        selection_manifest(basis['rotations'],[0]*35)
    with pytest.raises(ValueError,match='35 distinct'):
        selection_manifest(basis['rotations'],list(range(34))+[100])


def test_group_coefficients_reject_non_rotations(basis):
    group=[q5_matrix_float(g) for g in basis['rotations']]
    with pytest.raises(ValueError,match=r'SO\(3\)'):
        group_frame_coefficients(np.zeros((3,3)),group)
    with pytest.raises(ValueError,match=r'SO\(3\)'):
        group_frame_coefficients(np.diag([-1,1,1]),group)
    with pytest.raises(ValueError,match='3x3'):
        group_frame_coefficients(np.eye(4),group)


def test_ptm_qubit_only_guard():
    with pytest.raises(ValueError,match='qubit-to-qubit'):
        pauli_transfer_matrix(depolarizing(d=3))


def test_axis_angle_is_spatial_bloch_angle_not_half_angle():
    theta=np.pi/2
    u=unitary_from_axis_angle([0,0,1],theta)
    expected=np.diag([np.exp(-1j*theta/2),np.exp(1j*theta/2)])
    np.testing.assert_allclose(u,expected,atol=1e-13)
    np.testing.assert_allclose(pauli_transfer_matrix(unitary(u))[1:,1:],
                              np.array([[0,-1,0],[1,0,0],[0,0,1]]),atol=1e-13)
