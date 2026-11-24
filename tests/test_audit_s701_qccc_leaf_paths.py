"""Small exact/interval fixtures for the S7.1 review."""
from fractions import Fraction
from pathlib import Path
import sys

import numpy as np
import pytest

pytest.importorskip("flint")
from flint import acb_mat

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s701_qccc_leaf_paths import compare_adjoint,compare_sector
from qclab.qcs01_qccc_causal import rhs


@pytest.mark.parametrize("a,b",[(1,0),(1,1),(2,0)])
def test_path_adjoint_interval_agreement(a,b):
    rng=np.random.default_rng(701+a*10+b)
    z=rhs(a,b)
    for s in z.values():
        for j,v in s.items():
            x=rng.integers(-9,10,size=v.shape)+1j*rng.integers(-9,10,size=v.shape)
            s[j]=(x+x.conj().T)/16
    result=compare_adjoint(z,a,b)
    assert result["sector_count"]>0
    assert result["complex_entries_checked"]>0


def test_reject_disjoint_enclosures():
    with pytest.raises(ValueError,match="do not overlap"):
        compare_sector(acb_mat([[0]]),acb_mat([[1]]))


def test_reject_dimension_mismatch():
    with pytest.raises(ValueError,match="shape"):
        compare_sector(acb_mat([[0]]),acb_mat([[0,0]]))


def test_quadratic_promise_not_preserved_by_identity_mixing():
    # On the isotropic rotation family T=R/2 the squared Frobenius
    # norm is 3/4. The convex average of four Pauli rotations is D;
    # identity mixing of A_I with id gives T=3I/4.
    def polynomial_diagonal(entries):
        return sum(t*t for t in entries)-Fraction(3,4)
    rotations=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
    matrices=[tuple(Fraction(t,2) for t in r) for r in rotations]
    assert all(polynomial_diagonal(m)==0 for m in matrices)
    average=tuple(sum(m[i] for m in matrices)/4 for i in range(3))
    assert average==(0,0,0)
    assert polynomial_diagonal(average)==-Fraction(3,4)
    mixture=tuple((t+1)/2 for t in matrices[0])
    assert mixture==(Fraction(3,4),)*3
    assert polynomial_diagonal(mixture)==Fraction(15,16)
