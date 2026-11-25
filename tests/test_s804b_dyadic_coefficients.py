from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from s804b_dyadic import Ball,S,scalar,sqrt_q,matrix,exact_identity,export_grid
from s804b_coefficients import paths,cg,channels,switch_target,trace_adj,identity_adj,index
from s804_integer_psd import certify


def contains(v,re,im=0):
    assert abs(F(int(v.r),S)-F(re))+abs(F(int(v.i),S)-F(im))<=F(v.err,S)


@pytest.mark.parametrize("q",[F(1,3),F(-1,3),F(1,2),F(0)])
def test_rational_outward(q):
    contains(scalar(q),q)


@pytest.mark.parametrize("q",[F(2),F(5,7),F(1,4),F(0)])
def test_sqrt_outward(q):
    x=sqrt_q(q);lo=F(int(x.r),S);hi=lo+F(x.err,S)
    assert 0<=lo and lo*lo<=q<=hi*hi


def test_complex_multiply_and_matmul():
    a=scalar(F(1,3));b=scalar(F(-2,7))
    v=Ball(a.r,b.r,a.err+b.err)
    contains(v.mul(v),F(1,9)-F(4,49),F(-4,21))
    m=matrix([[v,a],[b,v]])
    p=m.matmul(m)
    contains(p.take((0,0)),F(1,9)-F(4,49)-F(2,21),F(-4,21))
    contains(p.take((0,1)),F(2,9),F(-4,21))


def test_kronecker_product():
    a=matrix([[scalar(F(1,3)),scalar(F(-2,7))]])
    b=matrix([[scalar(2)],[scalar(F(3,5))]])
    k=a.kron(b)
    for i,row in enumerate([[F(2,3),F(-4,7)],[F(1,5),F(-6,35)]]):
        for j,v in enumerate(row):contains(k.take((i,j)),v)


def test_cg_norms_and_phase():
    assert cg((1,0),0)=={1:(-1,F(1,2)),2:(1,F(1,2))}
    for n in range(1,7):
        for j,pp in paths(n).items():
            for p in pp:
                for m in range(-j,j+1,2):
                    assert sum(q for _,q in cg(p,m).values())==1
    assert [4*len(v) for v in paths(10).values()]==[168,360,300,140,36,4]


def test_identity_channel_promise_and_switch():
    ch=channels()
    c=ch[59]
    for i in range(4):
        for j in range(4):
            expected=(F(1,2) if i in (0,3) and j in (0,3) else 0)+(F(1,4) if i==j else 0)
            contains(c.take((i,j)),expected)
    sw=switch_target(c,c)
    # Trace of an unnormalized 4-input Choi is 4.
    contains(sw.take(np.diag_indices(16)).sum(),4)
    # Off-diagonal control block at identity unitaries, half-noise:
    # M = (5/16) Id + (1/2) D. Choi diagonal at T_in=T_out=0 is 9/16.
    contains(sw.take((0,10)),F(9,16))


def test_trace_identity_small():
    a=trace_adj({1:exact_identity(2)},2)
    contains(a[0].take((0,0)),F(1,2))
    contains(a[2].take((0,0)),F(3,2))
    b=identity_adj({0:exact_identity(2),2:exact_identity(2)},1)
    contains(b[1].take((0,0)),2)


def test_export_and_integer_gate():
    a=matrix([[scalar(2),scalar(F(1,3))],[scalar(F(1,3)),scalar(3)]])
    assert certify(*export_grid(a))["positive_verified"]


def test_external_index():
    assert index(2,1)==9
    assert sorted(index(c,p) for c in range(4) for p in range(4))==list(range(16))


def test_runner_imports_without_flint():
    runner=Path(__file__).resolve().parents[1]/"scripts/run_s804b_independent_certificate.py"
    subprocess.run([sys.executable,str(runner),"--help"],check=True,capture_output=True)
