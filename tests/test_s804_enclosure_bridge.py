from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
import pytest
from flint import arb,acb,acb_mat,ctx

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from export_s804_psd_enclosures import component,export_matrix
from s804_integer_psd import A_BITS,certify


@pytest.mark.parametrize("num,den",[(1,3),(-1,3),(1,2),(0,1)])
def test_outward_grid_contains_exact_rational(num,den):
    old=ctx.prec
    try:
        ctx.prec=96
        m,e=component(arb(num)/den)
        assert F(m-e,2**A_BITS)<=F(num,den)<=F(m+e,2**A_BITS)
    finally:ctx.prec=old


def test_bridge_hermitian_and_integer_gate():
    old=ctx.prec
    try:
        ctx.prec=96
        a=acb_mat([[2,acb(arb(1)/3,arb(1)/7)],
                   [acb(arb(1)/3,-arb(1)/7),3]])
        real,imag,rad=export_matrix(a)
        assert np.array_equal(real,real.T) and np.array_equal(imag,-imag.T)
        assert np.array_equal(rad,rad.T)
        assert certify(real,imag,rad)["positive_verified"]
    finally:ctx.prec=old
