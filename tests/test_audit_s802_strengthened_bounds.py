"""Numerical identity fixtures complement, not replace, the analytic proofs."""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s802_strengthened_bounds import B, derived, lower_bound, dephased_upper

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
PAULIS=(I,X,Y,Z)
D=tuple(np.outer(I[:,i],I[:,j])/np.sqrt(2) for i in range(2) for j in range(2))
MATRIX_UNITS=tuple(np.outer(I[:,i],I[:,j]) for i in range(2) for j in range(2))
U=(I-1j*X)/np.sqrt(2)
V=(I-1j*Y-1j*Z)/np.sqrt(3)


def cross(a,b,x):
    return sum(k@j@x@k.conj().T@j.conj().T for j in a for k in b)


def depol(x):
    return np.trace(x)*I/2


def noisy(u,eta):
    return (np.sqrt(1-eta)*u,*(np.sqrt(eta)*k for k in D))


def switch(a,b,rho):
    out=np.zeros_like(rho,dtype=complex)
    for j in a:
        for k in b:
            K=np.zeros((4,4),complex)
            K[:2,:2]=k@j
            K[2:,2:]=j@k
            out+=K@rho@K.conj().T
    return out


def test_exact_bound_arithmetic():
    d=derived(B)
    assert F(d["open_linf_radius"])==2*B/9
    assert F(d["open_l1_radius"])==4*B/9
    assert F(d["closed_square_lower"])==B-F(9,40000)>F(764,10**7)
    assert F(d["center_optimal_error_upper"])==F(13,32)


def test_anisotropic_and_square_bound():
    h=F(1,2);r=F(1,20000)
    assert lower_bound(h+r,h-r)==B-F(9,2)*r
    assert lower_bound(h+r,h)==B-F(9,4)*r
    assert lower_bound(h+2*B/9,h-2*B/9)==0
    assert lower_bound(h,h)==B
    assert lower_bound(0,0)==0


@pytest.mark.parametrize("bad",[-1,F(11,10)])
def test_invalid_noise_rejected(bad):
    with pytest.raises(ValueError):lower_bound(bad,0)
    with pytest.raises(ValueError):dephased_upper(0,bad)


def test_pauli_depolarization_and_bell_distance():
    for m in MATRIX_UNITS:
        assert np.allclose(sum(p@m@p.conj().T for p in PAULIS)/4,depol(m))
    bell=np.array([1,0,0,1],complex)/np.sqrt(2)
    rho=np.outer(bell,bell.conj())
    vals=np.linalg.eigvalsh(rho-np.eye(4)/4)
    assert np.allclose(vals,[-.25,-.25,-.25,.75])
    assert np.isclose(sum(abs(vals))/2,.75)


@pytest.mark.parametrize("m",range(4))
def test_interference_identities(m):
    x=MATRIX_UNITS[m]
    assert np.allclose(cross((U,),(V,),x),V@U@x@(U@V).conj().T)
    assert np.allclose(cross((U,),D,x),np.trace(U@x)*U.conj().T/2)
    assert np.allclose(cross(D,(V,),x),V*np.trace(x@V.conj().T)/2)
    assert np.allclose(cross(D,D,x),x/4)


@pytest.mark.parametrize("eta,lam",[(0,0),(.5,.5),(.2,.7),(1,1)])
def test_dephased_strategy_attains_claim_at_identity(eta,lam):
    rho=np.kron(np.ones((2,2))/2,np.array([[1,0],[0,0]]))
    s=switch(noisy(I,eta),noisy(I,lam),rho)
    c=s.copy()
    c[:2,2:]=0;c[2:,:2]=0
    measured=sum(abs(np.linalg.eigvalsh(s-c)))/2
    assert np.isclose(np.trace(s),1)
    assert np.isclose(measured,float(dephased_upper(eta,lam)))


def test_full_switch_off_diagonal_formula_noncommuting():
    a,b=noisy(U,.5),noisy(V,.5)
    rho=np.kron(np.ones((2,2))/2,np.array([[.5,.2j],[-.2j,.5]]))
    s=switch(a,b,rho)
    assert np.allclose(s[:2,2:],cross(a,b,rho[:2,2:]))
    assert np.allclose(s[2:,:2],s[:2,2:].conj().T)
    assert np.allclose(s[:2,:2],sum(k@j@rho[:2,:2]@j.conj().T@k.conj().T for j in a for k in b))
    assert np.allclose(s[2:,2:],sum(j@k@rho[2:,2:]@k.conj().T@j.conj().T for j in a for k in b))
