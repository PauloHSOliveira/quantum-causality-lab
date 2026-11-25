from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s806c_promise_kernel import (audit,rank,coefficient_matrix,relations,
    quaternion_polys,monomials,swap_probability)


def test_quadratic_basis():
    n,m=quaternion_polys()
    assert rank([[p.get(k,0) for p in [n]+m] for k in monomials(4,2)])==10


def test_exact_restriction_rank():
    basis,m=coefficient_matrix()
    assert len(basis)==55 and len(m)==35 and rank(m)==35


def test_relation_basis():
    basis,m=coefficient_matrix()
    v=[[p.get(k,0) for k in basis] for p in relations()]
    assert len(v)==20 and rank(v)==20
    assert all(sum(x*y for x,y in zip(row,w))==0 for row in m for w in v)


def test_pair_restriction_and_scope():
    a=audit()
    assert a["pair_restriction_rank"]==1225 and a["pair_kernel_dimension"]==1800
    assert a["switch_specific_indirect_reductions_excluded"] is False
    assert a["novelty_established"] is False


def test_swap_probability():
    assert swap_probability(F(3,4))==F(23,32)
    assert swap_probability(0)==F(5,8)
    assert swap_probability(F(3,4))-swap_probability(0)==F(3,32)


def test_rank_deficient():
    assert rank([[1,2,3],[2,4,6],[0,0,0]])==1
