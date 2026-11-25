"""Integer PSD tests do not require FLINT."""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from s804_integer_psd import A_BITS,U_BITS,exact_product,complex_product,certify


def test_exact_large_signed_products():
    a=np.array([[2**80+3,-2**65],[2**54,-2**91+5]],dtype=object)
    b=np.array([[-2**75,2**61+1],[2**82-1,2**50]],dtype=object)
    expected=np.array([[sum(a[i,k]*b[k,j] for k in range(2)) for j in range(2)]
                       for i in range(2)],dtype=object)
    assert np.array_equal(exact_product(a,b),expected)


def test_int64_extrema_exact():
    a=np.array([[-2**63,2**63-1]],np.int64)
    assert exact_product(a,a.T)[0,0]==2**126+(2**63-1)**2


def test_complex_product():
    a=(np.array([[1,2],[-3,4]],np.int64),np.array([[2,0],[1,-1]],np.int64))
    b=(np.array([[4,-2],[1,3]],np.int64),np.array([[0,1],[2,5]],np.int64))
    c=complex_product(a,b)
    expected=(a[0]+1j*a[1])@(b[0]+1j*b[1])
    assert np.array_equal(c[0],expected.real)
    assert np.array_equal(c[1],expected.imag)


def identity_fixture():
    a=np.eye(2,dtype=np.int64)*(1<<A_BITS)
    z=np.zeros_like(a)
    u=np.eye(2,dtype=np.int64)*(1<<U_BITS)
    return a,z,(u,z.copy())


def test_exact_identity():
    a,z,u=identity_fixture()
    c=certify(a,z,z,proposal=u)
    assert c["positive_verified"] and F(c["total_upper"])==0


def test_nonzero_enclosure_error():
    a,z,u=identity_fixture()
    e=np.ones_like(a)
    c=certify(a,z,e,proposal=u)
    assert c["positive_verified"] and F(c["perturbation_upper"])==F(2,2**A_BITS)


def test_nontrivial_hermitian_with_proposal():
    a=np.array([[4,1],[1,3]],np.int64)*(1<<A_BITS)
    im=np.array([[0,1],[-1,0]],np.int64)*(1<<A_BITS)
    c=certify(a,im,np.ones_like(a))
    assert c["positive_verified"] and F(c["total_upper"])<1


@pytest.mark.parametrize("kind",["negative","singular","wide_error","zero_proposal"])
def test_bad_matrix_or_proposal_is_inconclusive(kind):
    a,z,u=identity_fixture()
    e=z.copy()
    if kind=="negative":a[0,0]=-a[0,0]
    if kind=="singular":a[0,0]=0
    if kind=="wide_error":e[0,0]=1<<A_BITS
    if kind=="zero_proposal":u=(z,z)
    assert not certify(a,z,e,proposal=u)["positive_verified"]


@pytest.mark.parametrize("kind",["asymmetric_real","asymmetric_imag","negative_radius","float"])
def test_invalid_enclosure_rejected(kind):
    a,z,u=identity_fixture()
    im=z.copy();e=z.copy()
    if kind=="asymmetric_real":a[0,1]=1
    if kind=="asymmetric_imag":im[0,1]=1
    if kind=="negative_radius":e[0,0]=-1
    if kind=="float":a=a.astype(float)
    with pytest.raises(ValueError):certify(a,im,e,proposal=u)


def test_accumulator_limit_rejected():
    with pytest.raises(ValueError):
        exact_product(np.ones((1,361),dtype=np.int64),np.ones((361,1),dtype=np.int64))


def test_no_flint_imports(tmp_path):
    import subprocess
    script=Path(__file__).resolve().parents[1]/"scripts"
    code=f"""
import sys
import importlib.abc
class Block(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0]=='flint':
            raise ImportError('FLINT deliberately unavailable')
sys.meta_path.insert(0,Block())
sys.path.insert(0,{str(script)!r})
import s804_integer_psd
import verify_s804_integer_psd
assert 'flint' not in sys.modules
"""
    subprocess.run([sys.executable,"-c",code],check=True,cwd=tmp_path)
