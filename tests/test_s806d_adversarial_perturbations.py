from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s806d_adversarial_perturbations import (
    G,ceil_grid,plans,perturb,checked_i64,negative_controls,load_slack,load_report)
from s804_integer_psd import certify,hermitian,integer_array,norm_inf


def fixture(n=4):
    a=np.eye(n,dtype=np.int64)*G
    return a,np.zeros_like(a),np.ones_like(a)


def test_ceil_grid():
    assert ceil_grid(F(1,2*G))==1
    assert ceil_grid(F(2,G))==2


def test_joint_budgets():
    mu,m=F(1,10**6),F(1,1000)
    fixed,adjusted=plans(mu,m)
    assert fixed==("fixed",mu/2,0,m/2)
    _,alpha,s,beta=adjusted
    assert alpha>mu and s>0 and mu-alpha+F(s,G)>0
    assert m-64*F(s,G)-beta>0


def test_invalid_budget():
    with pytest.raises(ValueError):plans(0,F(1,1000))


@pytest.mark.parametrize("n",[3,4])
def test_complex_perturbation(n):
    a=fixture(n)
    out,actual=perturb(a,3,F(1,100),0)
    d=integer_array(out[0])-integer_array(a[0])
    e=integer_array(out[1])-integer_array(a[1])
    assert hermitian((d,e))
    assert F(norm_inf((d,e)),3*G)==actual<=F(1,100)
    assert np.any(e) and np.all(d.diagonal()<0)
    assert np.array_equal(out[2],a[2])
    assert certify(*out)["positive_verified"]


def test_shift_does_not_change_perturbation_budget():
    a=fixture()
    x,u=perturb(a,3,F(1,100),0)
    y,v=perturb(a,3,F(1,100),7)
    assert u==v and np.array_equal(y[0]-x[0],np.eye(4,dtype=np.int64)*21)
    assert np.array_equal(y[1],x[1])


def test_grid_overflow_rejected():
    with pytest.raises(ValueError):checked_i64(np.array([2**63],dtype=object))


def test_negative_controls():
    r=negative_controls(fixture())
    assert r["singular_proposal_rejected"] and r["negative_diagonal_rejected"]
    assert r["nonhermitian_enclosure_rejected"]


def test_archive_provenance():
    r,h=load_report()
    mu,sh=load_slack(r,h)
    assert mu>0 and len(sh)==64
