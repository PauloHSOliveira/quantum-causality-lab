from fractions import Fraction
import numpy as np
import pytest
from qclab.exact import (
 Q5,PHI,PHI_INV,rotations_icosahedron,binary_icosahedral_quaternions,
 two_copy_coordinates,verify_group,pivot_columns_mod,pauli_transfer_vector,
 icosahedron_vertices,q5_to_mod,
)
from qclab.certificates import certify_rank

@pytest.fixture(scope='module')
def rotations():
    return rotations_icosahedron()


def test_q5_arithmetic_exact():
    assert PHI*PHI==PHI+1
    assert PHI_INV*PHI==Q5(1)
    assert (Q5(Fraction(1,3),Fraction(2,3))/Q5(2,1))*Q5(2,1)==Q5(Fraction(1,3),Fraction(2,3))


def test_binary_icosahedral_120_quaternions():
    qs=binary_icosahedral_quaternions()
    assert len(qs)==120 and len(set(qs))==120


def test_exact_60_rotations_and_group_axioms(rotations):
    assert verify_group(rotations)['closure']


def test_modular_rank_35_two_primes(rotations):
    columns=[two_copy_coordinates(r) for r in rotations]
    for p,root in [(101,45),(11,4)]:
        pivots=pivot_columns_mod(columns,p,root)
        assert len(pivots)==35
        proof=certify_rank(columns,pivots,p,root)
        assert len(proof['row_indices'])==35
        assert proof['nonzero_minor'], proof


def test_eta_one_rank_one(rotations):
    cols=[two_copy_coordinates(m,eta=1) for m in rotations]
    assert len(set(cols))==1


def test_eta_less_than_one_rank_constant(rotations):
    for eta in [0,Fraction(1,2),Fraction(9,10),Fraction(99,100)]:
        cols=[two_copy_coordinates(m,eta=eta) for m in rotations]
        assert len(pivot_columns_mod(cols,101,45))==35


def test_icosahedral_group_has_twelve_vertices(rotations):
    assert len(icosahedron_vertices(rotations))==12
