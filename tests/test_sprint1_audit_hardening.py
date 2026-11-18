"""Audit hardening: denominator invertibility must be explicit in rank witnesses."""
import pytest
from fractions import Fraction
from math import gcd
from qclab.exact import rotations_icosahedron, two_copy_coordinates, q5_to_mod


@pytest.fixture(scope='module')
def columns():
    return [two_copy_coordinates(rotation) for rotation in rotations_icosahedron()]


@pytest.mark.parametrize('p,root',[(11,4),(101,45)])
def test_all_rank_certificate_coordinate_denominators_invertible(columns,p,root):
    assert (root*root-5)%p==0
    denominators={q.denominator for column in columns for x in column for q in (x.a,x.b)}
    assert denominators=={1,2,4,8,16,32}
    assert all(gcd(d,p)==1 for d in denominators)
    assert all(isinstance(q5_to_mod(x,p,root),int) for column in columns for x in column)


def test_bad_denominator_causes_explicit_failure():
    from qclab.exact import Q5
    with pytest.raises(ZeroDivisionError,match='Denominator divisible'):
        q5_to_mod(Q5(Fraction(1,11)),11,4)
