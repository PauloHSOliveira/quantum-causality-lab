from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s806a_type_quotient import audit,lift
from audit_s806b_spectral_slack import (spectral_bound,certify_slack,budget,
    load_report,load_sector)
from s804_integer_psd import A_BITS,U_BITS


def fixture(n=2,value=1,radius=0):
    real=np.eye(n,dtype=np.int64)*(value*2**A_BITS)
    imag=np.zeros_like(real)
    return real,imag,np.full_like(real,radius)


def proposal(n=2,den=1):
    p=np.eye(n,dtype=np.int64)*(2**U_BITS//den)
    return p,np.zeros_like(p)


def test_complete_topology():
    a=audit()
    assert a["labelled_nodes"]==65 and a["type_nodes"]==19
    assert (a["labelled_edges"],a["canonical_edges"],a["zero_edges"])==(64,18,46)
    assert len(a["rows"])==19
    assert a["quantum_reduction_formally_verified"] is False


@pytest.mark.parametrize("h",["AAA","ABBBA","AC"])
def test_invalid_history(h):
    with pytest.raises(ValueError):lift(h)


def test_canonical_lift():
    assert lift("BABA")==("B1","A1","B2","A2")


def test_identity_spectral_bound():
    r=certify_slack(fixture(),proposal())
    assert F(r["shifted_matrix_lambda_min_lower"])==1
    assert F(r["proposal_operator_norm_squared_upper"])==1


def test_scaled_congruence():
    r=certify_slack(fixture(value=4),proposal(den=2))
    assert F(r["shifted_matrix_lambda_min_lower"])==4
    assert F(r["proposal_operator_norm_squared_upper"])==F(1,4)


def test_nonzero_uncertainty():
    r=certify_slack(fixture(radius=1),proposal())
    assert F(r["shifted_matrix_lambda_min_lower"])==1-F(2,2**A_BITS)


def test_singular_proposal_rejected():
    p,i=proposal();p[1,1]=0
    with pytest.raises(ValueError,match="inconclusive"):
        certify_slack(fixture(),(p,i))


def test_zero_proposal_rejected():
    p,i=proposal();p[:]=0
    with pytest.raises(ValueError,match="inconclusive"):
        certify_slack(fixture(),(p,i))


def test_nonpositive_matrix_rejected():
    with pytest.raises(ValueError,match="inconclusive"):
        certify_slack(fixture(value=-1),proposal())


@pytest.mark.parametrize("u",["-1","1","2"])
def test_bad_congruence_bound(u):
    with pytest.raises(ValueError):spectral_bound(u,proposal())


def test_norm_product_not_single_row_norm():
    p=np.array([[1,1],[0,1]],dtype=np.int64)*2**U_BITS
    low,q2=spectral_bound(F(1,4),(p,np.zeros_like(p)))
    assert q2==4 and low==F(3,16)


def test_fixed_shift_budget():
    assert budget("1/100","1/1000","1/100","1/2000")==F(1,2000)


def test_adjusted_shift_budget():
    mu=F(1,100);m=F(1,1000)
    assert budget(mu,m,mu+m/128,0)==m/2
    assert budget(mu,m,mu+m/64,0)==0
    assert budget(mu,m,mu+m/32,0)<0


def test_pinned_archive_first_sector():
    r,h=load_report()
    assert len(h)==64 and len(r["sector_checks"])==36
    a=load_sector(r["sector_checks"][0])
    assert all(x.shape==(168,168) for x in a)
